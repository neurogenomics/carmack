# Barcode matcher acceleration

`extract-barcodes` spends most of its time in the fallback matching tiers (`KmerMatcher` and
`AlignmentMatcher`) and per-read structure traversal (`HybridExtractor`). This change speeds up
those three components without altering any barcode assignment, tie-break, ambiguity verdict, or
golden output (#35, #79, #91).

## What changed

1. **Deterministic sorted index and structural-window seed pruning (`KmerMatcher`).**
   `build_kmer_index` iterates `sorted(self.whitelist_set)` so k-mer postings and downstream
   target-index (`TGIDX`) candidate ordering do not depend on whitelist insertion order or hash
   randomisation. `collect_candidates` restricts its seed scan to the range of positions that can
   still land inside `component_window(read, max_errors)` after `best_window` extension:
   `expected_start` must satisfy
   `window_low - max_errors <= expected_start <= window_high - min_win_len + max_errors`, where
   `min_win_len = max(1, len(bc) - max_errors)`. Any seed outside that range is mathematically
   guaranteed to fail `start < window_low or end > window_high`, so skipping it cannot affect
   verified candidates or deduplication sets.
2. **Unconditional Pigeonhole + Myers semi-global prefilter (`AlignmentMatcher`).**
   Pure-ACGT whitelist entries of length at least `max_errors + 1` are partitioned into
   `max_errors + 1` disjoint contiguous blocks and indexed alongside precomputed Myers character
   bitmasks (`precompute_myers_masks`). Any pure-ACGT read substring within `max_errors` edits of
   a barcode must contain at least one block verbatim and pass the exact semi-global Myers check
   (`has_bounded_substring_match_precomputed`) over the extended read region that `best_window`
   can reach (`read[lo : hi + max_bc_len + 2 * max_errors]`). Surviving candidates — plus any
   unindexed short or wildcard-containing whitelist entries, and all entries whenever the extended
   read region contains a non-ACGT base — are aligned and re-measured through `align_seqs` and
   `best_window` as before. The prefilter runs unconditionally (not gated on log level or subclass
   introspection), and sanitised whitelist entries are cached once at construction.
3. **Precomputed barcode traversal plan (`HybridExtractor`).**
   The ordered `(component.name, component.length, previous_barcode_name)` tuple is computed once
   in `__init__` instead of walking `ReadStructure` on every read.

## Exact-output verification

- Full pytest suite and all 87 golden-output tests (`tests/test_golden_outputs.py`) pass without
  regenerating any golden file.
- Direct SHA-256 comparison of decompressed `extract-barcodes` outputs on the committed 2,000-read
  golden FASTQ files (`tests/data/golden/custom_seq_1_0_R1.fastq.gz` with shipped
  `carmack_custom_seq_1_0` chemistry and `tests/data/golden/hydrop_R1.fastq.gz` with shipped
  `hydrop` chemistry) matched byte for byte between `main` before the bit-vector edit distance, `main` with it, and
  this change for `r1_annotated.fastq.gz`, `bc_valid.txt.gz`, `bc_all.txt.gz`, `bc_counts.csv`,
  and the MultiQC payloads (aside from the single report timestamp line in `bc_stats.txt`).
  - `custom_seq_1_0.r1_annotated.fastq.gz` (decompressed SHA-256 prefix): `9f9c4a37060e9778`
  - `hydrop.r1_annotated.fastq.gz` (decompressed SHA-256 prefix): `1b21f8847277f30c`

## Benchmarks on committed golden fixtures

Measured on Apple M5 Max (18 logical CPUs, 128 GiB RAM, macOS, Python 3.12.12, `MPLBACKEND=Agg`,
single-threaded `gzip` fallback) using interleaved 3-repetition runs after one warmup per variant
against clean checkouts of `main` before the bit-vector edit distance (`main`), with it
(`edit distance`), and with this change (`Branch`).

### End-to-end CLI (`python -m carmack extract-barcodes`)

Includes Python interpreter startup, imports, pool setup, extraction, compression, and plotting.

| Workload (2,000 reads) | Workers | `main` median (s) | `edit distance` median (s) | Branch median (s) | Speedup vs `main` | Speedup vs `edit distance` |
|---|---:|---:|---:|---:|---:|---:|
| `custom_seq_1_0_R1.fastq.gz` | 1 | 32.045 | 8.886 | 2.862 | 11.20× | 3.11× |
| `custom_seq_1_0_R1.fastq.gz` | 8 | 7.727 | 3.436 | 2.432 | 3.18× | 1.41× |
| `hydrop_R1.fastq.gz` | 8 | 56.680 | 13.762 | 5.644 | 10.04× | 2.44× |

### In-process `BarcodeExtractor.extract_barcodes`

Excludes interpreter startup and module import overhead; includes worker pool, compression, and
report generation.

| Workload (2,000 reads) | Workers | `main` median (s) | `edit distance` median (s) | Branch median (s) | Speedup vs `main` | Speedup vs `edit distance` |
|---|---:|---:|---:|---:|---:|---:|
| `custom_seq_1_0_R1.fastq.gz` | 1 | 31.522 | 7.372 | 1.462 | 21.56× | 5.04× |
| `custom_seq_1_0_R1.fastq.gz` | 8 | 6.051 | 2.041 | 1.078 | 5.61× | 1.89× |

These are local 2,000-read fixture timings; on 8 workers, fixed process/import/plot overhead is a
large share of total wall time on `custom_seq_1_0`. Full-library wall-time speedup should be
measured on production-scale FASTQs with `pigz` available.

To reproduce on any checkout:

```bash
MPLBACKEND=Agg python -m carmack extract-barcodes \
  tests/data/golden/custom_seq_1_0_R1.fastq.gz \
  --chemistry carmack_custom_seq_1_0 \
  --output_dir /tmp/carmack_bench_out \
  --prefix custom_seq_1_0 \
  --cpu_count 8
```
