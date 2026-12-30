# neurogenomics/carmack

carmack is a read-preparation toolkit for single-cell libraries: barcode and UMI extraction, target
assignment, read preparation for alignment, deduplication and related steps. It is the
read-preparation tool behind the [jacquard](https://github.com/neurogenomics/jacquard) pipeline.

**Every issue, pull request, commit and review follows [`CONTRIBUTING.md`](CONTRIBUTING.md); read
it before any change.**

## Layout

Source lives in `carmack/`, one subpackage per stage; configuration is in `pyproject.toml`. Where
docs go is in `docs/development.md` ("Documentation").

## Working notes

- Before writing code, confirm the design with the person directing you; an issue alone is not
  agreement.
- Run the suite after each change (`docs/development.md`, "Running the tests").
- `git add -p` is interactive and unavailable; to split one file's hunks across commits, stage a
  filtered patch with `git apply --cached`.

- For changes to mate lookup, keep the first-token semantics of
  `ReadAnnotation.parse` and run the read-preparer and golden tests.
- Keep CLI help and version independent of plotting and cell calling imports.
  Run the fresh-interpreter checks in `tests/test_cli.py` when changing dispatch.

For changes to barcode extraction, follow the native and Python checks in
[docs/development.md](docs/development.md#native-barcode-extraction). Run the native tests
with a built executable and check the skip count. Never regenerate expected outputs for
a performance change.

For UMI changes, enable the UMI executable separately and check the canonical and general
header paths as described in the UMI extraction section of the development guide.

Target assignment shares the annotation stream with UMI extraction. Test both native and
Python paths when changing the stream. See the target assignment notes in the development guide.

For paired preparation, rebuild the native executable alongside the Python wrapper. Verify
both input streams and all five output streams using inherited descriptors on macOS and Linux.
Check missing and empty UMI fields with and without a sequenced insert. Verify that
unmatched barcode sequence and quality lengths agree before emitting mates. Check gzip
trailers after parser replay, including unused R2 tails. Follow the native paired
preparation section of the development guide. Keep Python pool lifecycle tests on the general
driver even when the native path is available. Check that early failures release both readers
before the caller discards the traceback.

When changing the shared FASTQ reader, run the NativeFraming tests with all four native
variables enabled. Keep malformed records separate from annotation replay and check
both mates. The binary and its Python callers must agree on the error statuses.
