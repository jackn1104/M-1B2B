# Validation

All 11 tests passed on macOS/Apple Silicon (2026-10-06).

- All 13 models checked against stored independent Python references.
- Maximum 1B/2B discrepancy: **6.97 × 10⁻¹² kcal/mol**.
- Python/C++ and serial/parallel agreement checked.
- Grid checksums, input validation, CBS formula, and cutoff checks passed.
- 39 grids contain 2,347,670 finite, unique tensor nodes.

Model coefficients are unchanged. These are implementation checks, not
new accuracy benchmarks. Linux and Windows builds have not been tested here.

```bash
python3 -m unittest discover -s tests -v
python3 benchmark.py
```
