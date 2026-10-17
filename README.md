# M-1B2B

Calculate the one-body and two-body correlation contributions to water-cluster
binding energies from an XYZ file, using precomputed grids. Python and C++
interfaces share the same engine.

| Method | Basis sets |
|---|---|
| MP2 | aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pVQZ, aug-cc-pV5Z |
| CCSD, (T), CCSD(T) | aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pVQZ |

## Quick start

Requires CMake 3.16+, a C++17 compiler, and Python 3.10+ for the Python interface.
No third-party Python packages are needed; OpenMP is optional.

```bash
git clone https://github.com/jackn1104/M-1B2B.git
cd M-1B2B
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release -j
python3 -m watercorr examples/dimer.xyz --method MP2 --basis aug-cc-pVTZ
```

The example gives **1B = -0.629047**, **2B = -1.525841**, and
**1B+2B = -2.154888 kcal/mol**. These are correlation contributions, not total
binding energies. Input must be a single XYZ frame in angstrom, ordered O H H
for each water. Run Python commands from this directory.

The C++ command accepts the same options:

```bash
./build/m-1b2b examples/cluster_102.xyz --method 'CCSD(T)' --basis Q --threads 4 --json
```

Without method or basis selection, both MP2 and CCSD(T) are evaluated at all
available basis sets. On Windows, use `build/Release/m-1b2b.exe`.

## CBS and optional ATM

`--cbs` adds a two-point inverse-cubic extrapolation of the **correlation binding
contribution**: Q/5 for MP2 and T/Q for CCSD(T), on the supplied geometry.
It does not implement the paper's full CBS2 protocol, separate electronic-energy
and optimized-monomer extrapolations, or the estimated CCSD(T)/5Z construction.

Use **`--cbs-cc-q5`** instead for the paper's **CCSD(T) Q/estimated-5 correlation
CBS**. It uses the same-geometry MP2 binding-correlation increment, canonical
optimized monomer references, and separate electronic cluster/monomer
extrapolations. It adds a labeled estimate without changing finite-basis rows.

```bash
python3 -m watercorr examples/cluster_102.xyz --method 'CCSD(T)' --basis Q --cbs-cc-q5 --atm --json
```

Both bases use the supplied XYZ unless `--five-xyz geometry5.xyz` is given.
This is still **correlation only**, not a total binding energy. Do not combine
the two CBS flags. [Equations and references](CBS.md).

`--atm` adds a separate, geometry- and basis-dependent three-body dispersion
correction. It is **off by default**. D/T/Q use their respective response grids;
5Z and CBS use ATM(Q), added once without extrapolating ATM. MP2+ATM is a
diagnostic comparison, not a canonical MP2 prediction.

```bash
python3 -m watercorr examples/ring_trimer.xyz --method 'CCSD(T)' --cbs --atm --json
```

With ATM enabled, `total` still means 1B+2B; `atm` and `total_with_atm` report the
additional correction and sum. ATM is undamped and includes every distinct
trimer: its cost grows cubically with cluster size. See [ATM details](ATM.md).

## Python API

```python
from watercorr import predict
rows = predict("examples/ring_trimer.xyz", method="CCSD(T)", basis="Q", atm=True)
print(rows[0]["total_with_atm"])  # kcal/mol
```

For C++ embedding, see `cpp/watercorr.hpp` (native energies in hartree).
Keep `models/` with the package, or set `--models PATH`. The `.bin` files are
ready-to-use binary grid models. Python and the library must use the same CPU
architecture.

Isolated-cluster energies only; pair correlation is zero beyond 15 Å (hard
cutoff). Coordinates outside the supported monomer domains are rejected.
No forces are provided.

[Model](MODEL.md) · [Source grids](data/README.md) · [Validation](VALIDATION.md)

```bash
python3 -m unittest discover -s tests -v
```

MIT license.
