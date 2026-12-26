# Independent arithmetic review of the 69,454-row certificate

**Result.** The original lower certificate passes. The same stored multipliers support a stronger floor when the residual is bounded by using additional linear combinations of the existing rows. At beta six I obtain

\[
y>0.32296311599458,\qquad u_L(6)>0.47212328772059.
\]

This remains below the conjectured threshold. No optimizer, new physical assumption, or positive semidefinite condition beyond the stored linear inequalities is needed for the improvement. The validity of the Wilson transfer and reflection arguments and the inherited analytic inequalities remains a premise.

| Method | Residual debit in y | Lower y | Lower u |
|---|---:|---:|---:|
| Original probability budgets | 0.0000005261545146159965 | 0.3229626184485631 | 0.4721232113215325 |
| Decode signed entries and charge cube mass jointly | 0.0000000890080391463150 | 0.3229630555950386 | 0.4721232784461340 |
| Also use projections to combine tables | 0.0000000286084878450947 | 0.3229631159945899 | 0.4721232877205901 |

All table entries are decimal truncations. The comparisons in the code use fractions, including the conversion from y to the plaquette. The input numerator divided by its denominator is 0.3229631446030777897071573… before debits.

## Reproduce

With assertions enabled, run the following command from the project root using Python 3.11 or later. Supply the unpacked directory containing the original `deeper.py` and `evidence/last.json.gz` as the final argument.

```sh
python3 -B axial/review/dual/check.py cascade/delivery
```

The check uses the standard library and original sparse model generators. It verifies the recorded proof independently of the original dual summation, table-budget checker, and spectral coefficient routines. The original 51,113-row model is taken from its generators. For the subsequent 18,341 rows it reuses the original entries for the older Gram families and four-wing blocks, then independently contracts and indexes their directions. It rebuilds the new conditional and spectral rows directly. This is an arithmetic audit, with dependence on the inherited row definitions and their analytic premises.

## Attempts to invalidate the certificate

The model has 44,720 nonnegative coordinates, 12,602 homogeneous equations and 69,454 homogeneous inequalities. I checked the unique integer indexing of all coefficients, the row offsets, the denominator sign, the sparse multiplier signs, and the support against 17,968 selected inequalities. The proof uses 9,908 equations and 15,322 inequalities. No weighted path row is used. The residual is zero on all path auxiliaries. Deliberate changes to a multiplier sign, an out-of-range index, an alternate spelling of an integer index, or a cap inequality are rejected.

Writing \(T^\top x=1, Ex=0, Ax\ge0\), the exact residual in numerator units is
\[
r=bT+E^\top h+A^\top w-D e_y,\quad D>0,\quad w\ge0.
\]
Consequently \(Dy\ge b-r^\top x\). The objective definition in the numerical model carries a factor of 10,000. The exact certificate and its residual use the single coordinate \(y\). The check reconstructs the energy equation with this factor and verifies the conversion \(u=t+\delta y\), where \(\delta\) is the fundamental logarithmic derivative gap. Bounds on y and on the energy floor can use one by separately discharging the case \(y>1\).

The independent spectral computation in `spectrum_audit.py` starts with the shifted Weyl alternant on the weight lattice and multiplies by the six weights of the fundamental and dual. It extracts highest-weight coefficients through Taylor order 55, with geometric remainders for both the zeroth and first moments. This checks the low-degree directed and mean gains, the constants for degrees at least twelve in the stated pairing argument, and the energy coefficients. Each output weight is bracketed on both sides so its upward rounding at precision \(10^{-7}\) is fixed. The exact prefactors exceed the stored lower values 1.071198 and 0.05121516. Reducing the prefactor before replacing a nonnegative gain by a potentially negative support is valid. Final coefficients on nonnegative columns are rounded toward positive infinity after merging repeated columns.

### Actual extension rows

| Row family | Stored | Charged |
|---|---:|---:|
| Cap mass | 119 | 114 |
| Conditional quadratic directions | 1,302 | 1,146 |
| Cap supports | 1,651 | 1,440 |
| Signed histograms, directed | 3,542 | 2,217 |
| Signed histograms, paired | 1,875 | 1,189 |
| Seven labels, directed | 755 | 243 |
| Seven labels, paired | 441 | 144 |
| Four-wing directions | 575 | 531 |
| Signed slice directions | 312 | 197 |
| Further Gram and output directions | 7,769 | 2,710 |
| **All additional rows** | **18,341** | **9,931** |

The signed histogram orbits have 6 singleton, 29 double and 84 quadruple classes. Each of the 119 has a positive weighted direction. The matrices within a class coincide after simultaneously permuting the two fundamental signs where required. This proves coverage of all 400 ordered pairs in the symmetry-reduced sense. Finite directions alone give a lower bound on the full matrix problem.

I checked the two aggregate cap equations against the ordered signed-cube cells, verified all 400 conditional matrices by indexing the legs directly, and computed the 16 vacancy-count aggregates from the signed histograms. Both signs of the output are generated directly from the ordered source. One specified leg gives each single-leg mass. Two positions are counted in the mixed-cap identity. In particular the higher-only cap support still uses the full activity-activity mass.

### Budget verification

`probability.py` counts ordered configurations and reduces table-mass identities using exact combinations of the actual equalities. The normalization uses 9,604 ordered square assignments folded into 2,888 coordinates. For each cap orbit with base coordinate \(p\), the two cap columns have combined mass at most \(p\) and receive the same ordered multiplicity as \(p\). The 16 charged tables have disjoint coordinates. For a nonnegative table with \(\sum_j m_jx_j\le1\), the original debit \(\max(0,\max_j r_j/m_j)\) is valid. The individual historical coordinates and the signed-face upper caps are also checked. For the stored certificate the only remaining positive residual costs are the unit coordinate and the signed-face coordinates.

## How the two improvements work

### 1. Signed cube residual

Let \(j\) index an all-unequal triple of opposite pairs. Its signed value is \(T_j=2x_j-1\). Keep the constant \(r_j/2\) in \(r_jx_j=r_j/2+(r_j/2)T_j\), even when it is negative. Summed over the 32 shifted coordinates this constant nearly cancels the residual on the unit coordinate. Select an actual stored slice row
\[
x_u + 2q T_j + q^2 x_v\ge0,\qquad q r_j<0.
\]
The diagonal cells u and v have an equal opposite pair, so their values are already unshifted. This gives
\[
(r_j/2)T_j\le |r_j|(x_u+q^2x_v)/(4|q|).
\]
The script checks each selected row including its orientation. It uses \(|q|=1\) or \(3\).

For any coordinate i with an equal pair, let \(m_i\) count its ordered cube representatives whose first or second pair is equal. All such coordinates occur, and all these cells are nonnegative. Summing the third pair gives the recorded square marginal. The first two pairs are confined to a subset of the ordered square table, so \(\sum_i m_ix_i\le1\). The code proves this using the cube-to-square equations and the actual equivalences of four-count square sums. The remaining coefficients can therefore be charged by one maximum. This replaces the combined face and unit debit of 0.0000004385932151626175… by 0.0000000014467396929360….

### 2. Marginal projections

`rebate.py` reduces the residual using the same homogeneous equations and nonnegative multiples of the cap inequalities. For each cap pair add \(\max(0,r_F,r_H)(p-D_F-D_H)\), making both cap residuals nonpositive. Eliminate several coarse coordinates by direct equality substitution, then pass finer residuals toward their parent marginals.

For a child coordinate j occurring in \(n_j\) projection equations, assign a share \(r_j/n_j\) to each. Orient a projection row so its child coefficients \(v_j\) are positive. Subtract that row times \(\max_j r_j/(n_jv_j)\) over its child coordinates. After processing all rows in one family with the original shares, every child residual is nonpositive. Only actual equality rows are used, so these multipliers may have either sign.

Finally, for each square word take the maximum residual over the four vacancy counts. Aggregate the resulting coefficients and mass multiplicities over classes whose four-count sums are equal by explicit equations. The largest ratio bounds the square contribution. Every remaining table uses its original valid budget.

For an extension retaining the same columns and projection families, call `rebate.projected_debit(d, res, tables)` on the unnormalized residual with the sign convention above. Its return value replaces the entire original loss before dividing by D. Check the new rows separately. The function accepts the table dictionary from `probability.tables(d)`. The regular and revised bounds can be compared without assuming either one always dominates.
