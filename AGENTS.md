# neurogenomics/carmack

carmack is a read-preparation toolkit for single-cell libraries: barcode and UMI extraction, target
assignment, read preparation for alignment, deduplication and related steps. It is the
read-preparation tool behind the [jacquard](https://github.com/neurogenomics/jacquard) pipeline.

These are the instructions for every coding agent working in this repository (`CLAUDE.md` only
imports this file). Setup, code style, the test suite and the golden-output baseline are described
in `docs/development.md`; read it before changing code.

## Public, publication-bound repository

carmack is public. jacquard is being built for publication and for eventual inclusion in nf-core,
so carmack must be citable, versioned and reviewable by outsiders. Write everything (code, tests,
docs, commit messages, PR descriptions and reviews, issues and comments) for an external reader who
was not part of the work.

- **Concise, but complete where it matters.** Lead with the verdict or the change. Keep the details
  that would change a decision: the measured number and what it measures, the data it was measured
  on, the file and line, and the caveat (one library, projected, untested).
- **Check claims before repeating them**, including figures quoted in PRs and issues. A speed-up is
  measured end to end on real reads against `main`, not on synthetic reads or a re-implemented
  reference; mark a number you could not reproduce as unverified. A performance or algorithmic
  claim matches what the code does and states the chemistry, whitelist and hardware it was
  measured with, so that someone else can reproduce it.
- **No private or site-specific details** in code, tests (deny-lists included), docs, commit
  messages, PR descriptions, issues or comments: no personal paths or usernames, HPC site, cluster
  or host names, compute-accounting figures, internal sample or delivery identifiers, or links to
  private repositories. Name people only to credit authorship.
- **No internal planning labels** (agent names, deliverable numbers, phase tags, internal fault
  codes) in any of these either.
- **Citation and release readiness come first.** Treat anything that would stop a pipeline from
  citing a specific carmack version (no release tag, wrong authors, no citation file, output
  changes without a version bump) as a blocker, not a nit.

## Working on a change

- Agree the design with the user before writing code, and split a large task into smaller ones:
  one concept per PR, closing its issue (`Closes #N`). Link existing issues and PRs rather than
  duplicating work in flight.
- Check closed issues and PRs before proposing a design change. A settled decision (for example
  the fixed-length UMI slice, #66) is reopened only with new evidence and the maintainers'
  agreement in an issue first. A change that departs from a rule here says why in its issue and
  updates the rule in the same PR.
- Work test-first with `pytest`, and run the suite from the repository root after each change.
- A change that alters any output must show up as a diff in the golden-output baseline; re-bless it
  deliberately, never to make a failing test pass.
- A performance change keeps every output byte-identical to `main` (#35) and keeps the matcher
  contracts (#79, #91).
- Keep CLI `--help`, docstrings and behaviour in sync, and make every user-facing feature work end
  to end across stages.
- Design and benchmark notes go in `docs/design/` (see `docs/development.md`). Reproduce them with
  the CLI or a committed script, not a long script pasted into Markdown.
- Commit subjects follow Conventional Commits, with a scope where one applies
  (`perf(barcode): ...`).

## Code

- Source lives in `carmack/`, one subpackage per stage; configuration is in `pyproject.toml`.
- `black`, `isort` and `ruff` own formatting and linting, so do not hand-format.
- Type hints on every function signature; docstrings on public functions and classes.
- Comment the reason, not the mechanics, and only where the code cannot say it.
- Write only the code the change needs: no unused helpers or speculative options, no drive-by
  refactors of unrelated code, and no production branches that exist only so a test can reach them.
- No fast paths that depend on the environment or the log level (for example one skipped under
  `logging.DEBUG`, or chosen by inspecting `type(self)`), and no special cases on exact float
  equality.

## Tests

- The `tests/` directory is flat and named after the source modules: `carmack/umi/umi_extractor.py`
  is tested in `tests/test_umi_extractor.py`.
- Group tests in classes, use fixtures for setup and `pytest.mark.parametrize` for scenarios, and
  assert with `assertpy`'s `assert_that`.
- Reuse the existing fixture helpers (for example the BAM builders in `tests/test_linear_dedup.py`)
  rather than writing duplicates.
- Test product behaviour, deterministically: no wall-clock timing assertions, no tests that only
  check arithmetic done in the test itself, and floats compared with a tolerance.
- Keep tests isolated: write files under `tmp_path`, and never touch the network.
