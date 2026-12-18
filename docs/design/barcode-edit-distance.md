# Barcode edit distance

Barcode matching scores candidate windows by global unit-cost Levenshtein distance, with `N` as a
symmetric wildcard. `carmack/barcode/barcode_utils.py` computes that distance with Myers'
bit-vector algorithm, putting `N` into the match masks. The algorithm is exact and unbounded, so
there is no fallback path. Candidate windows, chemistry, allowed errors and ambiguity ranking are
unchanged from the dynamic-programming version it replaced.

## Correctness

- `tests/test_edit_distance.py` checks the bit-vector distance against a scalar dynamic-programming
  oracle, including long strings, wildcards and custom wildcard markers.
- The full suite and all golden-output cases pass without updating expected outputs.
- On two paired-read subsets of production libraries, every extraction product matched the
  previous implementation: annotated FASTQ and barcode tables (compared decompressed), barcode
  counts, MultiQC JSON and the plot. The text report differed only in its generation timestamp.

This establishes that the outputs are unchanged on the tested inputs. It says nothing about
barcode-assignment accuracy.

## Speed

Wall time per extraction command on one 32-CPU node, in the same container for both versions. The
median of three paired repetitions is shown, including interpreter startup, compression and
plotting.

| Workload                              | Workers | Before (s) | After (s) | Median paired speed-up |
| ------------------------------------- | ------: | ---------: | --------: | ---------------------: |
| Library A, 20,000 pairs (lane prefix) |       8 |      50.23 |     13.69 |                  3.66× |
| Library A, 20,000 pairs (lane prefix) |      16 |      27.60 |      8.63 |                  3.20× |
| Library B, 20,000 pairs (enriched)    |       8 |     225.59 |     57.54 |                  3.89× |
| Library B, 20,000 pairs (enriched)    |      16 |     116.11 |     30.81 |                  3.77× |

Library B's subset over-represents reads that previously failed extraction, so neither subset is a
representative sample of its library. On a 200,000-read subsample of a third production library,
barcode-extraction CPU time fell 4.6× with startup excluded. These are small-workload results.
They do not establish full-library or full-pipeline speed-up.
