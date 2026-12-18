# neurogenomics/carmack

carmack is a read-preparation toolkit for single-cell libraries: barcode and UMI extraction, target
assignment, read preparation for alignment, deduplication and related steps. It is the
read-preparation tool behind the [jacquard](https://github.com/neurogenomics/jacquard) pipeline.

These are the instructions for every coding agent working in this repository (`CLAUDE.md` only
imports this file). Setup, code style, the test suite and the golden-output baseline are described
in `docs/development.md`; read it before changing code.

## Public, publication-bound repository

carmack is public. jacquard is being built for publication and for eventual inclusion in nf-core,
so carmack must be citable, versioned and reviewable by outsiders. Write everything (code, docs,
commit messages, PR reviews and issue comments) for an external reader who was not part of the
work.

- **Concise, but complete where it matters.** Lead with the verdict or the change. Keep the details
  that would change a decision: the measured number and what it measures, the data it was measured
  on, the file and line, and the caveat (one library, projected, untested).
- **Check claims before repeating them**, including figures quoted in PRs and issues. A speed-up is
  measured end to end on real reads against `main`, not on synthetic reads or a re-implemented
  reference; mark a number you could not reproduce as unverified.
- **No private or site-specific details**: no personal paths or usernames, HPC site or host names,
  internal sample or delivery identifiers, or links to private repositories. Name people only to
  credit authorship.
- **Citation and release readiness come first.** Treat anything that would stop a pipeline from
  citing a specific carmack version (no release tag, wrong authors, no citation file, output
  changes without a version bump) as a blocker, not a nit.

## Working on a change

- Agree the design with the user before writing code, and split a large task into smaller ones.
- Work test-first with `pytest`, and run the suite from the repository root after each change.
- A change that alters any output must show up as a diff in the golden-output baseline; re-bless it
  deliberately, never to make a failing test pass.

## Code

- Source lives in `carmack/`, one subpackage per stage; configuration is in `pyproject.toml`.
- `black`, `isort` and `ruff` own formatting and linting, so do not hand-format.
- Type hints on every function signature; docstrings on public functions and classes.
- Comment the reason, not the mechanics, and only where the code cannot say it.
- Write only the code the change needs: no unused helpers or speculative options.

## Tests

- The `tests/` directory is flat and named after the source modules: `carmack/umi/umi_extractor.py`
  is tested in `tests/test_umi_extractor.py`.
- Group tests in classes, use fixtures for setup and `pytest.mark.parametrize` for scenarios, and
  assert with `assertpy`'s `assert_that`.
- Keep tests isolated: write files under `tmp_path`, and never touch the network.
