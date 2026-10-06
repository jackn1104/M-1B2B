# Correlation grids

## Grids

The 39 `.csv.gz` files are lossless copies of the source CSV grids. Decompress
with standard gzip tools or read with Python's `gzip.open`. `manifest.json`
records SHA-256 for both the compressed file and the original CSV bytes,
row counts, columns, tensor dimensions, and the model that uses each file.

Distances are in angstrom and angles in degrees. The column `E` is an
**absolute electronic correlation energy in hartree**: a monomer energy in
the 1B files, and a rigid dimer energy in the 3D/6D files. It is not already
a pair interaction. The evaluator subtracts the matching monomer references
to obtain the 1B deformation and 2B interaction contributions.

The 6D files are symmetry-expanded grids. Their fitted angular representation
need not reproduce every source node exactly. There is no RHF, induction,
or ATM data in these grid files.

Fitting-dimer geometries and fitting-target tables are not distributed.
Model binaries and coefficients are unchanged from the preceding release.

`validation.json` records the grid packaging audit: finite, unique, complete
tensor nodes, source hashes, and 1B/3D binary agreement. Angular spline
coefficients were not rebuilt. This is an evaluator and data distribution,
not a standalone grid-generation or model-refitting workflow.
