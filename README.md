# M-1B2B

Predict the **correlation contribution to water-cluster binding energy** from
an XYZ structure using precomputed one-body and two-body models:

\[
\Delta E^{\mathrm{corr}}_{\mathrm{M-1B2B}}
=\sum_i\Delta E_i^{\mathrm{corr},1B}
+\sum_{i<j}\Delta E_{ij}^{\mathrm{corr},2B}.
\]

No electronic-structure calculation or training is needed. The Python interface
and standalone C++ program share one optimized native evaluator and identical
bundled models. License: MIT.

**M-1B2B** is the method name, with M = MP2, CCSD, (T), or CCSD(T).
This repository contains correlation contributions only, not the RHF model,
induction, or ATM. It is a private prepublication release.

## Quick start

Requirements: CMake 3.16+, a C++17 compiler, and Python 3.10+ for the Python
interface. Python needs **no third-party packages**. Run these commands in this
repository:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release -j
python3 -m watercorr examples/dimer.xyz
./build/m-1b2b examples/dimer.xyz
```

On Windows, use `build/Release/m-1b2b.exe` and add `--models models`.
This is a source-checkout distribution: keep `models/`, `watercorr/`, and `build/`
together. Run Python from this directory, or add it to `PYTHONPATH`.
If calling the executable through a PATH alias, supply `--models /path/to/models`.
Python and the library must have the same CPU architecture. On Apple Silicon,
use native ARM Python (for example `/opt/homebrew/bin/python3`), not an Intel
Python running under translation. A mismatched library produces an explicit error.

Both commands print MP2 at **aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pVQZ,
aug-cc-pV5Z**, followed by CCSD(T) at **aug-cc-pVDZ, aug-cc-pVTZ,
aug-cc-pVQZ**. Columns are 1B, 2B, and their sum, in kcal/mol.

## Select a model

```bash
python3 -m watercorr examples/ring_trimer.xyz --method MP2 --basis aug-cc-pVQZ
./build/m-1b2b examples/dimer.xyz --method 'CCSD(T)' --basis aug-cc-pVTZ
python3 -m watercorr examples/dimer.xyz --method CCSD
python3 -m watercorr examples/dimer.xyz --method '(T)' --json
```

| Correlation method | Available basis sets |
|---|---|
| MP2 | aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pVQZ, aug-cc-pV5Z |
| CCSD | aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pVQZ |
| (T) | aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pVQZ |
| CCSD(T) | aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pVQZ |

Combined CCSD(T) uses its own fitted model. It is not defined as the sum of the
separately fitted CCSD and (T) predictions. Unsupported combinations fail clearly.

## Python API

```python
from watercorr import predict

rows = predict('examples/dimer.xyz', method='MP2', basis='aug-cc-pVTZ')
print(rows[0]['total'])  # correlation binding contribution, kcal/mol

# Evaluate all default models together; retain loaded models between calls.
rows = predict('examples/cluster_102.xyz', cbs=True, threads=4)
for row in rows:
    print(row['method'], row['basis'], row['total'])
```

For native embedding, `cpp/watercorr.hpp` exposes `watercorr::evaluate`.
It accepts model filenames and flat Angstrom OHH coordinates; native results
are in **hartree**, unlike the Python API and CLI. Link against `watercorr`.

## CBS correlation extrapolation

```bash
python3 -m watercorr examples/dimer.xyz --cbs
./build/m-1b2b examples/dimer.xyz --method 'CCSD(T)' --cbs
```

The optional estimates use

\[
E_{\mathrm{corr}}^{\mathrm{CBS}}=
\frac{Y^3 E_{\mathrm{corr}}(Y)-X^3 E_{\mathrm{corr}}(X)}{Y^3-X^3}.
\]

MP2 uses Q/5 (X=4,Y=5); CCSD(T) uses T/Q (X=3,Y=4).
Both models are evaluated on the supplied **same geometry**. This extrapolates
the modeled correlation binding contribution only—not HF, geometry, or an
uncertainty interval. The CBS option is not exposed for the separate components.

## Input and physical meaning

Supply a **single standard XYZ frame**, coordinates in Angstrom, with each
water listed consecutively as O H H. The first line is the atom count; the
second is a comment (which may be blank). No ions or other elements are supported.
See the three complete examples. No automatic atom regrouping is performed.

1B is the monomer correlation change relative to the model's equilibrium
monomer reference; 2B is the pair correlation interaction. Negative values
stabilize binding. These are **not total MP2 or CCSD(T) binding energies**.
To obtain a composite binding estimate, add a separately evaluated HF binding
energy using the same geometry and consistent monomer-reference convention.
Correlation contributions of order 3B and higher are omitted.

Pair energies use a hard O-O cutoff: the existing long-range tail is retained
through exactly 15 Angstrom, and the pair energy is zero beyond 15 Angstrom.
There is no switching region. This introduces an energy discontinuity at the
cutoff; the 1B term is unchanged. The implementation is for isolated clusters, **not periodic systems**.
No forces, geometry optimization, or Monte Carlo validation is supplied.
Monomer geometries outside the tabulated domains and O-O separations below the
model minimum are rejected. Exact per-model limits and reference energies are
recorded in `models/manifest.json`. Angular interpolation retains the research
model's boundary handling; passing an input check is not an accuracy guarantee.

## Performance

The evaluator uses compiled interpolation kernels, contiguous spline contractions,
cached immutable models, shared pair geometry across methods, and per-thread
workspaces. It does not use unsafe floating-point fast-math or alter the model
to gain speed. All-pair evaluation costs O(N²) time without storing an N² matrix.

OpenMP is optional. CMake detects it where available, including a Homebrew libomp
installation on macOS; otherwise evaluation is serial. `--threads 4` selects
four threads when OpenMP is enabled. For repeated geometries, reuse one Python
process to amortize model loading. Batch all desired methods in one call.

## Source grids

`data/grids/` contains all 39 source correlation grids (13 method/basis
combinations, each with 1B, 3D, and 6D data), losslessly compressed as CSV.gz.
`models/` contains their ready-to-use native representations.

Fitting-dimer geometries and fitting-target tables are not distributed.
See [data/README.md](data/README.md) for grid definitions and validation limits.
No new fitting or electronic-structure calculations were performed for this release.

The Python import remains `watercorr`, and `water-correlation` remains an
executable alias for compatibility. Both executables use the same engine.

## Validation

```bash
python3 -m unittest discover -s tests -v
python3 benchmark.py
```

Tests compare all 13 models on a dimer, ring trimer, and 102-water cluster
against stored results from the independent research Python evaluator. They
also check file hashes, Python/C++ parity, parallel parity, analytic CBS,
monomer behavior, and invalid inputs. Numerical implementation agreement is
not a new scientific accuracy benchmark. See `VALIDATION.md` for measured results.

Model binaries and test references are versioned. Do not replace a model with
another fit without updating its provenance, checksum, and validation results.
The software includes no remote services, telemetry, or runtime downloads.
