# Validation

All 23 tests passed on macOS/Apple Silicon (2026-10-17).

- All 13 models checked against stored independent Python references.
- Maximum 1B/2B discrepancy: **6.97 × 10⁻¹² kcal/mol**.
- Python/C++ and serial/parallel agreement checked.
- Grid checksums, input validation, CBS formula, and cutoff checks passed.
- 39 grids contain 2,347,670 finite, unique tensor nodes.
- Optional ATM matched the independent research implementation for the dimer,
  ring trimer, and 102-water example at D/T/Q; maximum difference:
  **1.25 × 10⁻¹⁴ kcal/mol** (test tolerance 10⁻¹⁰ kcal/mol).
- ATM checks cover analytic equilateral/linear limits, zero for monomers and
  dimers, R⁻⁹ decay, rigid-motion/monomer/H-exchange invariance, response-grid
  integrity, invalid inputs, thread agreement, and Python/C++ output.
- ATM(Q) is added once to CBS output; the original `total` field is unchanged.
- Without `--atm`, C++ output including CBS is byte-identical to the previous
  release for all three example structures. Original correlation model files,
  source grids, and stored correlation reference results are unchanged.
- The separate `--cbs-cc-q5` option matched all 35 saved paper CCSD(T)
  correlation CBS rows, with and without ATM, within **1.61 × 10⁻¹¹ kcal/mol**
  (tolerance 2 × 10⁻⁸). Seven cases are bundled as regression fixtures:
  w2, w3 ring, w4 ring, w10_1, both w53 structures, and w102. These are
  evaluation geometries, not fitting data.
- Q/5 tests verify canonical optimized-reference reconstruction, separate
  Q/5 geometries, electronic/binding closure, Python/C++ agreement, invalid
  requests, and unchanged finite-basis rows. All nine pre-update CLI outputs
  (three examples, each with defaults, `--cbs`, and `--cbs --atm`) were
  byte-identical after the Q/estimated-5 addition.

Model coefficients are unchanged. These are implementation checks, not
new accuracy benchmarks. Linux and Windows builds have not been tested here.
The optional response grids retain the existing provenance and limitations
listed in `models/atm/manifest.json`; this update does not validate response
convergence or short-range dispersion accuracy.

```bash
python3 -m unittest discover -s tests -v
python3 benchmark.py
```
