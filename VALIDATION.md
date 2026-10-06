# Release validation

## M-1B2B packaging audit (2026-10-06)

Version 0.1.2 changes the release name and adds the source grids.
Fitting-dimer geometries and target tables are not distributed.
All 13 model binaries and both
numerical-kernel source files are byte-identical to version 0.1.1.
The new `m-1b2b` command and the compatibility `water-correlation` command
share the same native evaluator. No new performance algorithm is introduced.

The data audit verified 39 finite complete tensor grids (2,347,670 rows).
All 1B/3D arrays match their binary
models to 1e-12 hartree; the CC source-grid hashes match saved fit provenance.
See `data/validation.json` for scope and limitations.

The rebuilt release passed all 11 unit tests on 2026-10-06. Maximum
1B/2B discrepancy from the stored independent research-Python references
was 6.97e-12 kcal/mol. The executable-alias test also passed. A packaging
row-count test was corrected to parse CSV records rather than count blank
lines; no source grid data were changed.

Validated on Apple Silicon/macOS with AppleClang, native Python, and OpenMP.
Linux and Windows builds have not yet been run locally.

## Numerical agreement

The 13 exported models were evaluated on three fixed example geometries:
2, 3, and 102 waters. For these 39 method/basis/geometry cases, the maximum
absolute difference in either the 1B or 2B contribution from the independent
research Python evaluator was **7.05e-12 kcal/mol**. Test tolerance is 2e-6
kcal/mol, allowing platform-dependent floating-point rounding.

Python-interface/C++-CLI and serial/parallel tests require agreement to eight
decimal places in kcal/mol. Tests also cover model checksums, analytic
inverse-cubic CBS, monomer-only evaluation, rigid rotation/translation,
unavailable methods, truncated models, malformed XYZ, and out-of-domain waters.

The public Python interface calls C++; interface parity alone is therefore
not independent validation. `tests/reference.json` provides the independent
research Python comparison. These checks establish implementation consistency,
not accuracy against new quantum-chemistry calculations or liquid observables.

## Timing

Warm-cache median, 30 repetitions, 102 waters / 5,151 pairs, including Python
XYZ reading and result formatting into dictionaries (not terminal printing):

| Evaluation | Time (ms) |
|---|---:|
| Seven default models in separate calls, 1 thread | 50.78 |
| Seven default models together, 1 thread | 43.94 |
| Seven default models together, 4 threads | 13.26 |
| MP2/aug-cc-pVTZ alone, 1 thread | 7.15 |

This is approximately 3.8x faster for a four-thread batch than seven separate
single-thread calls on this machine. Model loading is excluded; a fresh CLI
process pays that cost. Hardware, compiler, CPU load, geometry, and thread
count affect timing. Run `python3 benchmark.py` to measure your system.

## Release boundaries

No electronic-structure calculations were rerun. Source datasets and production
models were not modified. This release exports the existing models and preserves
their coefficients. Version 0.1.1 adds a hard pair cutoff strictly beyond
15 Angstrom, without changing the 1B contribution. On 35 fixed clusters from
2 to 102 waters, only the 102-water case changes (94 excluded pairs).
MP2 changes range from +0.016547 to +0.019405 kcal/mol across D/T/Q/5;
CCSD(T) changes range from +0.018473 to +0.022014 across D/T/Q.
These are cutoff-induced shifts, not errors against canonical energies.
Tests at 14.999999, 15, 15.000001 and 16 Angstrom verify the hard boundary.
Stored original reference values remain preserved; cutoff shifts are recorded
separately in tests/cutoff_shifts.json. Earlier timing numbers above describe
the pre-cutoff implementation. Binary
files use little-endian IEEE-754 doubles; big-endian machines are not supported.
No claim of improved scientific accuracy follows from the runtime optimizations.
