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
