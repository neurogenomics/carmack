# Contributing to carmack

carmack is public and is the read-preparation tool behind the
[jacquard](https://github.com/neurogenomics/jacquard) pipeline, which is bound for publication and
nf-core, so these rules apply to every contributor, human or agent. Setup, code style, running the
tests and the golden-output baseline: [docs/development.md](docs/development.md).

A **release blocker** stops a release tag.

## 1. Issues and pull requests

- A behaviour change starts from an issue, so the design is agreed before code is written. Check
  open and closed issues and PRs first: link work already in flight, and reopen a settled decision
  only with new evidence.
- Branch from `main` as `<type>/<short-slug>` and open the PR against `main`.
- One concept per PR, closing its issue (`Closes #N`). The description says what changed, why, and
  how it was tested.
- Merge with a merge commit, never squash or rebase, so atomic commits survive.

## 2. Commits and versions

- Subjects follow [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/). One
  concept per commit, even within one PR.
- Versions come from `vX.Y.Z` git tags; never set one by hand in `pyproject.toml`.
- **Release blockers:** no `CITATION.cff` with current authors and version, or an output change
  released under an existing version.

## 3. Changing behaviour

- Work test-first with `pytest`. Never re-bless the golden baseline to make a failing test pass
  ([docs/development.md](docs/development.md), "Golden output baseline").
- A performance change keeps every output byte-identical to `main`.
- Every change keeps the matcher contracts: a barcode is assigned only when the read justifies it
  (ambiguous reads stay unassigned), and each component is searched only within the chemistry's
  declared drift, with a lone candidate corroborated before it is accepted.
- Keep CLI `--help`, docstrings and behaviour in sync, and make every user-facing feature work end
  to end across stages.

## 4. Code and tests

- Type hints on every function signature; docstrings on public functions and classes.
- A comment gives the reason, not the mechanics, in terms of the data, the chemistry or the tool's
  behaviour, and never refers to an issue, PR, review or conversation.
- Write only the code the change needs: no unused helpers, speculative options, drive-by refactors
  or production branches that exist only so a test can reach them.
- `tests/` is flat and named after the source modules (`carmack/umi/umi_extractor.py` →
  `tests/test_umi_extractor.py`). Group tests in classes, use fixtures and
  `pytest.mark.parametrize`, assert with `assertpy`'s `assert_that`, and reuse the existing fixture
  helpers.
- Tests check product behaviour, deterministically and in isolation: no wall-clock assertions,
  floats compared with a tolerance, files under `tmp_path`, no network.

## 5. Claims and public-repository hygiene

- Check a claim before stating or repeating it. A speed-up is measured end to end on real reads
  against `main`, not on synthetic reads or a re-implemented reference, and states the chemistry,
  whitelist and hardware. Mark a number you could not reproduce as unverified.
- Nothing private or site-specific in code, tests (deny-lists included), docs, agent files, commits,
  PRs, issues or comments: no personal paths or usernames, HPC site or host names,
  compute-accounting figures, internal sample or delivery identifiers, private repository links or
  internal planning labels. Name data by public accession or a generic description, never by an
  internal ID, and people only to credit authorship.
- You are responsible for everything you submit, however it was written: review and understand any
  AI-generated code before opening a PR.

Contributions are made under the repository's MIT licence.
