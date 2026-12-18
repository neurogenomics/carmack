# carmack documentation

Start with the top-level [`README.md`](../README.md) for installation and CLI usage.

## Contributing

- [Contributing rules](../CONTRIBUTING.md): issues, pull requests, commits, versions
  and public-repository hygiene.
- [Development](development.md): setup, git hooks, code style, running the tests, and the
  golden output baseline.

## Outputs

- [prepare-reads outputs](prepare-reads-outputs.md): every file `prepare-reads` writes,
  and the layout of the scRNA barcodes record.

## Design notes

Why an internal works the way it does, one topic per file.

- [Compressed output](design/compressed-output.md): `pigz` for writing, and why a failed
  compressor or decompressor fails the stage.
- [Target assignment workers](design/assign-targets-workers.md): the `assign-targets`
  worker pool, its default cap of 16, and its memory footprint.
- [Prepare-reads writer lifecycle](design/prepare-reads-writer-lifecycle.md): the ordering
  of gzip writers and the forked worker pool in `prepare-reads`.
- [Barcode edit distance](design/barcode-edit-distance.md): the bit-vector distance, how its
  output was shown to be unchanged, and what its timings do and do not establish.
- [Barcode matcher acceleration](design/matcher-acceleration.md): k-mer scan pruning,
  alignment prefiltering, plan caching, exact-output checks, and fixture timings.
