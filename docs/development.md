# Development

## Setup

carmack targets Python 3.12. Install it editable with the dev tools and the test
dependencies:

```sh
pip install -e ".[dev,tests]"
```

Install `pigz` too if you want timings that match production; see
[Compressed output](design/compressed-output.md).

## Git hooks

Version-controlled hooks live in `.githooks/`. Enable them once per clone:

```sh
git config core.hooksPath .githooks
```

The `pre-commit` hook auto-formats staged Python with `isort` then `black`,
using the config in `pyproject.toml`. Install the dev tools with
`pip install -e ".[dev]"`. Skip it for a single commit with
`git commit --no-verify`.

## Code style

`black` (line length 99) and `isort` (black profile) format the code; `ruff` lints it. All
three read their configuration from `pyproject.toml`.

## Running the tests

```sh
python -m pytest
```

Run pytest from the repo root, otherwise an installed copy of `carmack` can shadow the
source tree and produce different files.

CI runs the suite inside the `Dockerfile`'s `test` target (`.github/workflows/tests.yml`).
To reproduce that locally:

```sh
docker build --target test -t carmack:test .
docker run --rm carmack:test
```

## Golden output baseline

`tests/test_golden_outputs.py` runs real barcode extraction, UMI extraction, target
assignment and prepare-reads stages over committed FASTQ inputs and compares their gzip,
text and plot outputs against blessed copies in `tests/data/golden/expected/`. It exists so
that any change to the matchers shows up as a diff rather than going unnoticed. Each case
runs only the stages its chemistry supports: the `carmack_custom_seq_1_0` cases run all
four, the HyDrop cases stop after barcode extraction, since that chemistry declares neither
a UMI component nor a target index.

The MultiQC `*_mqc.json` payloads are deliberately not blessed. They are asserted instead
against the shape MultiQC requires of a custom-content file, and against the exact set of
payloads the stages that ran should have produced, so a change to what the stats say does
not force a rebless, while a payload MultiQC could not read still fails.

Three small cases run as part of the normal suite (about 15s). One of the three is
`carmack_custom_seq_1_0_primd`, which has no blessed baseline: it is built by padding the
`carmack_custom_seq_1_0` input into the primd layout and runs the MultiQC payload checks
alone, so that all three shipped chemistries are covered without a third set of goldens.
Two full-scale 2000-read cases are marked `only_run_with_direct_target`, so they are
skipped unless `-k` selects them; that tier takes under three minutes, most of it the
HyDrop case.

```sh
python -m pytest tests/test_golden_outputs.py            # always-run tier
python -m pytest tests/test_golden_outputs.py -k golden  # adds the full-scale tier
```

A failing golden test means the pipeline's output changed. Work out whether that change
was intended before doing anything else. If it was, re-bless the goldens and review the
resulting diff as part of the change:

```sh
CARMACK_REGEN_GOLDEN=1 python -m pytest tests/test_golden_outputs.py
CARMACK_REGEN_GOLDEN=1 python -m pytest tests/test_golden_outputs.py -k golden
```

## Documentation

`README.md` is the first-touch document: what carmack is, how to install it, and how to
drive the CLI in general. Keep module-specific detail out of it.

Everything else goes under `docs/`:

- `docs/development.md` (this file) is contributor how-to: setup, tooling, tests.
- `docs/design/<topic>.md` records why an internal works the way it does, one file per
  topic. Add a new file rather than growing an existing one, and link it from
  [`docs/README.md`](README.md).

## Paired read lookup

The pairing iterator compares the first whitespace-delimited token of each header,
including any mate suffix. A blank header has an empty identifier. The full header passes
through unchanged so the worker can decode annotations once. Check this contract with
`python -m pytest tests/test_read_preparer.py tests/test_golden_outputs.py`.

## CLI startup

Keep plotting and cell calling imports inside their command handlers. A workflow
can invoke `carmack --version` for every task, including stages that never plot
or compute a cell matrix. Run `python -m pytest tests/test_cli.py` to test
metadata commands in a fresh interpreter and dispatch to both handlers.

## Native barcode extraction

The Linux image builds the barcode engine from `carmack/native/blood` with Blood 0.0.26
and verifies the compiler archive against the platform digest recorded in the Dockerfile.
The compiler is absent from the runtime image. The container sets `CARMACK_NATIVE_BIN` to
the compiled executable. Set it to `0` to run Python. A normal Python installation needs
no compiler and uses Python unless a native executable is explicitly provided or packaged.

For a source checkout with Blood 0.0.26 on PATH, run from the project root

```sh
export CARMACK_NATIVE_BIN="$PWD/carmack/native/blood/carmack-blood"
(cd carmack/native/blood && blood check && blood lint && blood test && blood build --opt 3 -o "$CARMACK_NATIVE_BIN")
python -m pytest tests/test_native_backend.py
python -m pytest tests/test_golden_outputs.py -k golden
CARMACK_NATIVE_BIN=0 CARMACK_NATIVE_UMI_BIN=0 python -m pytest
```

The native path requires POSIX named pipes and uses the same compression tools as
the Python path. The Python caller passes the resolved layout and whitelists as data.
The native program processes bounded batches in order and returns the read count with
the extraction statistics. For gzip and plain files, construction checks only the first
record for emptiness. Explicitly reading the total or requesting the Python batch size
before extraction can still require a full pass. LZ4 retains the initial count.
All four native stages share the FASTQ reader. It ignores blank lines between records,
trims trailing ASCII whitespace and permits a final quality line without a newline.
Each record must have an identifier after `@`, a `+` separator and equal sequence and
quality lengths. A missing final quality line is an error, even after a complete batch.
The native process returns status 5 on a framing error. Its caller raises `ValueError`
instead of retrying a malformed record with the general annotation parser. Status 4
remains reserved for supported Python replay. The annotation wrapper checks the
first record before parsing its header and checks the full input before replay. Rebuild the binary and update the
wrappers together. Only use output files from a successful command, as a failed
barcode stream can leave partial output files.

With all four native variables set to the rebuilt binary, run
`python -m pytest tests/test_native_backend.py -k NativeFraming` to exercise both
compressed and uncompressed barcode inputs and the downstream stages. Run the
read preparation tests below to check unused mates after a successful match.

### UMI extraction

The container also sets `CARMACK_NATIVE_UMI_BIN` to the same binary. Use
`CARMACK_NATIVE_UMI_BIN=0` to force Python for this stage independently. To test a local
build, set `CARMACK_NATIVE_UMI_BIN="$CARMACK_NATIVE_BIN"` when running
`python -m pytest tests/test_umi_extractor.py`. The fast path streams gzip input through
the configured compressor, which should be pigz for performance measurements.

Python validates the initial header, supplies the resolved layout and writes the reports.
The native path handles canonical headers. If input needs the general parser, for example
when a tag is repeated or the UMI is already annotated, the staged output is discarded and
Python processes the file from the beginning. Empty, plain and LZ4 inputs use Python.
An I/O failure stops the command.

## Native target assignment

The image sets `CARMACK_NATIVE_TARGET_BIN` to the compiled executable. Set it to
`0` to use the Python worker pool. For a source checkout, set it to the absolute
path of the same executable built for barcode extraction.

The native stream handles canonical gzip reads for a single variable-position
target. The configured whitelist, seed, window and edit budget come from the same
assigner as the Python path. Multiple targets and layouts requiring position
checks stay on the general matcher. If an annotation needs the general parser,
the staged output is discarded and the input is processed again in Python.
Python writes all reports. Test both paths with
`python -m pytest tests/test_target_assigner.py tests/test_umi_extractor.py`
and the full golden suite. The pool harness explicitly exercises Python.

## Native paired preparation

The image sets `CARMACK_NATIVE_PREPARE_BIN` to the same executable. Set this variable to
`0` to use the Python pool, or to the local build path when testing a source checkout.
The native path takes paired gzip streams with a single target, a homopolymer after the
UMI and a fixed-length flank after the target. Python supplies the layout and writes the
reports. Other layouts use the general driver. A matched read must carry its UMI tag even
when the insert was not sequenced. Reject empty values as well. Check the barcode sequence
and quality lengths before writing unmatched records. Unusual annotations and failed mate searches
are replayed in an isolated directory with Python for its normal parsing and errors.

The paired stream inherits seven anonymous POSIX pipes from Python, two for gzip readers
and five for compressors. The native reader takes ownership of the child descriptors
directly. This avoids reopening pipe paths through `/dev/fd` on macOS. Rebuild the
binary with the matching Python checkout because the layout now carries descriptor
numbers. A missing mate or a failed codec must leave existing FASTQs intact. If replay
succeeds, both inputs are checked for valid records and intact gzip trailers before
any staged FASTQs replace existing files. This includes unmatched trailing mates. Python closes both input iterators on
every exit, including a failed first pairing or a writer that could not start.

Run `blood test` in `carmack/native/blood`. From the repository root run
`python -m pytest tests/test_read_preparer.py` and
`python -m pytest tests/test_golden_outputs.py -k golden` with the native path set and
with all four native variables set to `0`.
