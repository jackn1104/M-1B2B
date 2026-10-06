# M-1B2B

Python and C++ evaluation of the **one-body + two-body correlation contribution
to water-cluster binding energy** from an XYZ file.

$$
\Delta E^{\mathrm{corr}}_{\mathrm{M-1B2B}}
=\sum_i\Delta E_i^{\mathrm{corr},1B}
+\sum_{i<j}\Delta E_{ij}^{\mathrm{corr},2B}.
$$

| Method | Basis sets |
|---|---|
| MP2 | aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pVQZ, aug-cc-pV5Z |
| CCSD, (T), CCSD(T) | aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pVQZ |

## Build and run

Requires CMake 3.16+, C++17, and Python 3.10+ for the Python interface.
No third-party Python packages are needed. OpenMP is optional.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release -j
python3 -m watercorr examples/dimer.xyz
./build/m-1b2b examples/dimer.xyz
```

Input: one XYZ frame in angstrom, with consecutive O H H waters.
Output: 1B, 2B, and their sum in kcal/mol.
Default: all MP2 and CCSD(T) basis sets listed above.

```bash
python3 -m watercorr examples/dimer.xyz --method MP2 --basis aug-cc-pVQZ
./build/m-1b2b examples/dimer.xyz --method 'CCSD(T)' --basis aug-cc-pVTZ
python3 -m watercorr examples/cluster_102.xyz --cbs --threads 4 --json
```

`--cbs` adds inverse-cubic correlation extrapolation: Q/5 for MP2 and T/Q
for CCSD(T), evaluated on the supplied geometry.

## Python API

```python
from watercorr import predict
rows = predict("examples/dimer.xyz", method="MP2", basis="aug-cc-pVTZ")
print(rows[0]["total"])  # correlation binding contribution, kcal/mol
```

For C++ embedding, see `cpp/watercorr.hpp`; native API energies are in hartree.
Keep `models/` beside the source package; use `--models PATH` if needed.
Python and the native library must use the same CPU architecture.
On Windows, the executable is `build/Release/m-1b2b.exe`.

## Contents

- `models/`: 13 ready-to-use models.
- `data/grids/`: 39 compressed source grids.
- `examples/`: dimer, trimer, and 102-water XYZ files.
- [Model](MODEL.md) · [Grid format](data/README.md) · [Validation](VALIDATION.md).

Isolated-cluster energies only. Pair contributions are zero beyond 15 Å
(hard cutoff). These are correlation contributions, not total binding energies.

```bash
python3 -m unittest discover -s tests -v
```

MIT license.
