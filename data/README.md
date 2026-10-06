# Grid data

39 losslessly compressed CSV grids: 1B, 3D, and 6D for each model.

- Distances: angstrom. Angles: degrees.
- `E`: absolute electronic correlation energy in hartree.
- 1B files contain monomer energies; 3D/6D files contain rigid-dimer energies.
- Matching monomer references are subtracted by the evaluator.
- 6D grids are symmetry-expanded and represented by an angular fit.

`manifest.json` lists model mappings, dimensions, and checksums.
`validation.json` records the grid checks. Fitting datasets are not included.
