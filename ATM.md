# Optional ATM

`--atm` evaluates the isotropic oxygen-centered Axilrod–Teller–Muto contribution:

$$
E_{\rm ATM}=\sum_{i<j<k} C_{9,ijk}
\frac{1+3\cos\theta_i\cos\theta_j\cos\theta_k}
{(R_{ij}R_{jk}R_{ki})^3},\qquad
C_{9,ijk}=\frac{3}{\pi}\int_0^\infty
\alpha_i(i\omega)\alpha_j(i\omega)\alpha_k(i\omega)\,d\omega.
$$

Distances are in bohr and C9 in hartree bohr⁹. The result is an irreducible
three-body contribution: monomer and pair subtraction is not needed. It is
zero for one or two waters and can be positive or negative for a trimer.

The molecular isotropic responses are interpolated from the existing D/T/Q
grids in HOH angle, mean OH length, and absolute OH-length difference.
Ten-point transformed Gauss–Legendre quadrature gives a separate C9 for each
trimer. This preserves the paper's basis-specific, undamped calculation;
no response values or parameters have been refitted. The response is not a
CCSD(T)-specific response calculation. Exact axes, source hashes, response
provenance, constants, and the existing Q proxy-node caveat are recorded in
[`models/atm/manifest.json`](models/atm/manifest.json).

No damping or distance cutoff is applied. This dispersion term is not a
complete short-range three-body correlation potential. All distinct triples
are evaluated with OpenMP when available; work scales as O(N³).

For a finite basis, the matching D/T/Q response is used. At 5Z the Q response
is reused, not relabeled as an independent 5Z result. With `--cbs`, ATM(Q) is
added once to the extrapolated correlation binding contribution; ATM itself
is not extrapolated. The output records `atm_basis` explicitly.

`total` remains the original 1B+2B value. `atm` and `total_with_atm` are added
only when requested. ATM is supported with CCSD(T) and, as a diagnostic, MP2;
it is not attached separately to CCSD and (T), which would risk double counting.

The ATM conversion uses the original calculation's 627.5094740631 kcal/mol
per hartree. The unchanged correlation engine uses 627.5095. Keeping these
constants preserves both sets of existing results.
