# Model definition

For method M and basis B, the predicted correlation binding contribution is
the sum of monomer deformation correlation and pair interaction correlation.
Monomer reference energies and flexibility coefficients are recorded in
`models/manifest.json` in hartree and the corresponding coordinate units.

The monomer surface uses local six-point Lagrange interpolation along each
coordinate. The rigid pair surface combines its trilinear 3D base with an
angular expansion whose coefficient fields use tensor-product cubic splines.
The radial continuation and anchored long-range tail are retained from the
research model.

Within the pair grid's radial cutoff, the flexibility correction is

\[
\delta_{\rm flex}=E_{\rm rigid}\,\Delta r_d
\left[c_0+c_1(\cos\theta_{\rm HB}-1)\right],
\qquad E_{2B}=E_{\rm rigid}+\delta_{\rm flex}.
\]

Here the donor hydrogen-bonded O-H displacement is relative to the
method/basis-specific equilibrium monomer. Angles are converted consistently
before trigonometric evaluation. The coefficients are loaded, not fitted at
runtime. Beyond the radial cutoff the existing anchored dipole tail is used
without this flexibility modulation through 15 Angstrom. For O-O separations
strictly greater than 15 Angstrom the pair contribution is zero, without a
switching function. There is no independent additive residual
layer in this release.

Models for combined CCSD(T), CCSD, and (T) have separate fitted parameters.
They are available as separate predictions; do not assume exact additivity of
the fitted surfaces. The bundled inputs were conventional frozen-core
correlation calculations, not density-fitted estimates.

Examples preserve the supplied research geometries. Comparing different basis
models on one example does not reoptimize that geometry for each basis. Check
the reference convention when adding these results to HF binding energies.

## Citation

The associated manuscript's final bibliographic record has not yet been
provided for this release. Add its author-approved citation before public
publication; no placeholder DOI is supplied.
