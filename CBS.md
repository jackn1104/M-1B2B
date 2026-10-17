# CCSD(T) Q/estimated-5 correlation CBS

`--cbs-cc-q5` adds the correlation part of the paper's CBS2 estimate. The existing
`--cbs` option and all finite-basis results are unchanged. No new fit is performed.
The new option requires CCSD(T) among the selected methods; it does not add an
MP2 CBS row. It works in both Python and C++.

## Reconstruction

All energies below are correlation energies in hartree. Let
`GQ` be the supplied XYZ and `G5` the optional `--five-xyz` geometry. If omitted,
`G5 = GQ`. Each reference is the canonical monomer correlation energy at that
method's own optimized geometry for the stated basis.

First convert each native model binding contribution to its canonical reference:

$$
\Delta E_M^X(G)=E_{M,\mathrm{model}}^{X,\mathrm{corr}}(G)
-N E_{M,\mathrm{ref}}^{X,\mathrm{corr}}.
$$

The electronic model energy is recovered using the model's native monomer
reference, not by treating its reported binding contribution as an absolute
electronic energy. The reference shift belongs to the 1B contribution; pair
energies are unchanged.

On the **same G5 geometry**, estimate

$$
\Delta E_{\mathrm{CCSD(T)}}^5(G5)=
\Delta E_{\mathrm{CCSD(T)}}^Q(G5)
+\Delta E_{\mathrm{MP2}}^5(G5)-\Delta E_{\mathrm{MP2}}^Q(G5).
$$

Then reconstruct the estimated electronic correlation:

$$
E_{\mathrm{CCSD(T)}}^{5,\mathrm{corr}}(G5)=
\Delta E_{\mathrm{CCSD(T)}}^5(G5)
+N E_{\mathrm{CCSD(T)},\mathrm{ref}}^{5,\mathrm{corr}}.
$$

Apply the Q/5 inverse-cubic formula separately to the electronic cluster and
optimized monomer energies:

$$
L(E^Q,E^5)=\frac{125E^5-64E^Q}{61},\qquad
\Delta E^{\mathrm{corr}}_{\mathrm{CBS}}=
L\!\left(E^{Q,\mathrm{corr}}(GQ),E^{5,\mathrm{corr}}(G5)\right)
-N L\!\left(E_{\mathrm{ref}}^{Q,\mathrm{corr}},E_{\mathrm{ref}}^{5,\mathrm{corr}}\right).
$$

The optimized correlation references are approximately:

| Method | Q (hartree) | 5 (hartree) |
|---|---:|---:|
| MP2 | -0.28605526 | -0.29300577 |
| CCSD(T) | -0.29772425 | -0.30307375 |

Full-precision values, source hashes, table identifiers, and conversion
constants are in [`models/cbs_cc_q5_provenance.json`](models/cbs_cc_q5_provenance.json).
The paper's historical conversion from native kcal/mol output is retained.

## Output and ATM

The added row is labeled `CBS(Q/5-estimated)`, with `estimated: true`.
`total` is the electronic-first **correlation binding** result in kcal/mol.
`one_body` and `two_body` give its decomposition (equal to `total` within
floating-point precision). JSON `correlation_details` exposes the Q/estimated-5
electronic inputs, CBS limits, monomer references, and binding-increment inputs
in hartree. `same_geometry` records whether the Q and 5 coordinates match.

With `--atm`, ATM(Q) is evaluated on GQ and held fixed at both Q and estimated 5.
It therefore adds once to the CBS correlation result. `total` remains without
ATM; `total_with_atm` includes it. No ATM extrapolation or monomer ATM is added.

```python
from watercorr import predict
rows = predict("geometryQ.xyz", method="CCSD(T)", basis="Q",
               cbs_cc_q5=True, five_xyz="geometry5.xyz", atm=True)
print(rows[-1]["total_with_atm"])
print(rows[-1]["correlation_details"])
```

For small clusters, reproducing a particular paper row requires its actual Q
and 5 input geometries. The program neither optimizes nor selects geometries.
The estimate is not an independently calculated CCSD(T)/5Z energy, and this
correlation-only package does not compute the full total-binding CBS2 value.
