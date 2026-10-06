# Model

M-1B2B combines monomer correlation deformation and pair correlation interaction.
Reference energies and fitted coefficients are in `models/manifest.json`.

The 1B grid uses six-point Lagrange interpolation. The rigid pair surface
combines a trilinear 3D grid and a spline-interpolated angular expansion.

$$
\delta_{\mathrm{flex}}
=E_{\mathrm{rigid}}\,\Delta r_d
\left[c_0+c_1(\cos\theta_{\mathrm{HB}}-1)\right].
$$

Here, \(\Delta r_d\) is the donor bonded O–H displacement from its reference.
The correction applies through 11 Å; the anchored tail continues through
15 Å. Pair energy is zero beyond 15 Å, without tapering.

CCSD(T) uses its own fitted model, not the sum of separate CCSD and (T) fits.
All models describe frozen-core correlation. No forces are supplied.
