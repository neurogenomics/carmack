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
- Use the shared progress_bar factory for stage displays. Test normal, verbose and hidden runs in tests/test_cli.py, including restoration after errors.
- Preserve coordinate order, signed template lengths and missing UMI handling in BAM tagging. Run tests/test_tagging_deduplication.py before the full suite.
- Test missing and empty UMI values on both arms in `tests/test_read_preparer.py`.
  Check matched reads before dropping empty inserts. For retained unmatched reads,
  check the UMI and barcode FASTQ lengths before writing either mate.
