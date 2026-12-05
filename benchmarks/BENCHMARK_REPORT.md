# Lightweight exact-DP benchmark

- Command: `python benchmarks/benchmark.py`
- Python: 3.13.14
- Platform: Windows 11 (`Windows-11-10.0.26200-SP0`)
- Repetitions: 7 per design; runtime is the median.

| Design | Blocks | Attainable support | Peak DP support | Cumulative DP states | Denominator digits | Median runtime (s) |
|---|---:|---:|---:|---:|---:|---:|
| Worked example | 8 | 17 | 17 | 82 | 11 | 0.000030 |
| Unequal blocks | 12 | 12 | 12 | 101 | 10 | 0.000033 |
| Deterministic | 50 | 88 | 88 | 2,267 | 71 | 0.000636 |
| Deterministic | 200 | 355 | 355 | 35,743 | 283 | 0.011163 |

The script prints each denominator as an exact integer. Cumulative DP states are
the sum of the nonzero support sizes after each block; this is a support-size
diagnostic, not the number of DP transitions or a general performance guarantee.
These measurements describe this environment and these designs only.

## Three-arm joint DP benchmark

- Command: `python benchmarks/benchmark_three_arm.py`
- Python: 3.13.14
- Platform: Windows 11 (`Windows-11-10.0.26300-SP0`)
- Repetitions: 5 per design; runtime is the median. Peak memory is measured
  separately with Python `tracemalloc`.

| Design | Blocks | Joint support | Denominator digits | Median runtime (s) | Peak traced memory (MiB) |
|---|---:|---:|---:|---:|---:|
| Worked-example-sized, balanced 1:1:1 | 8 | 271 | 26 | 0.010301 | 0.08 |
| Balanced 1:1:1 | 20 | 1,518 | 65 | 0.163173 | 0.65 |
| Balanced 1:1:1 | 40 | 6,211 | 130 | 1.314677 | 3.33 |
| Variable arm ratios | 8 | 10,039 | 26 | 0.313839 | 3.78 |

These are deterministic valid designs with fixed outcomes and uniformly
randomized fixed arm counts; the variable-ratio case cycles through
`(3,3,3)`, `(2,3,4)`, `(4,2,3)`, and `(3,4,2)`. Joint support is the number of
distinct weighted-contrast pairs in the final distribution, not the number
of DP transitions. `tracemalloc` reports traced Python allocations rather
than total process memory. The larger support and runtime for the eight-block
variable-ratio case illustrate that block count alone does not determine cost:
the contrast lattice and allocation ratios affect state growth. These results
are measurements for these designs and this environment, not a general
performance guarantee.
