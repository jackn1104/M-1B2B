# M-1B2B

Python and C++ implementations of **MP2(1B2B)** and
**CCSD(1B2B)+(T)(1B2B)** for water-cluster correlation binding energies.

| Model | Basis sets |
|---|---|
| MP2(1B2B) | aVDZ, aVTZ, aVQZ, aV5Z |
| CCSD(1B2B)+(T)(1B2B) | aVDZ, aVTZ, aVQZ |

## Build and run

Requires CMake 3.16+, C++17, and Python 3.10+ for the Python interface.

```bash
git clone https://github.com/jackn1104/M-1B2B.git
cd M-1B2B
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
python3 -m watercorr examples/dimer.xyz --method MP2 --basis T
./build/m-1b2b examples/dimer.xyz --method 'CCSD(T)' --basis Q
```

Input: one XYZ frame in angstrom, with consecutive O H H waters.
Output: 1B, 2B, and their sum in kcal/mol. These are correlation contributions;
add the HF binding energy to obtain the total binding energy.
The command-line name `CCSD(T)` selects CCSD(1B2B)+(T)(1B2B).

## Optional CBS and ATM

- `--cbs`: inverse-cubic correlation extrapolation, Q/5 for MP2 and T/Q for CCSD(T).
- `--cbs-cc-q5`: the paper's CCSD(T) Q/estimated-5 correlation CBS protocol.
  Use this instead of `--cbs`.
- `--atm`: add three-body dispersion, off by default. CBS uses ATM(Q).

```bash
python3 -m watercorr examples/cluster_102.xyz --method 'CCSD(T)' --basis Q --cbs-cc-q5 --atm --json
```

With ATM enabled, `total` remains 1B+2B; `total_with_atm` includes ATM.
