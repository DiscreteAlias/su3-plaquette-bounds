# Exact arithmetic review of the two Signed certificates

**Finding.** Both finite lower certificates pass. The improved floor still follows when all weighted path inequalities and their budgets are discarded. This last check shortens the list of analytic premises for the advertised endpoint. A valid Wilson bound also needs the asserted operator inequalities and the physical interpretation of the marginal equations.

## Arithmetic reproduced

| Program | Lower end for y, rounded down | Upper bound on residual charge | Multipliers |
|---|---:|---:|---:|
| Joint | 0.3082199850801646255 | 0.0000000102240538271 | 756 |
| Adjacent | 0.3144263423266941538 | 0.0000000070337091028 | 2,291 |
| Signed | 0.3155138479865740759 | 0.0000000187634282383 | 24,676 |
| Signed with minor cuts | 0.3155165605170374386 | 0.0000000219623006205 | 25,685 |

The finite point before the sweep has y exactly 15148319911861005312/48000000000000066719. I checked each equation and inequality on the integer point. I derived the 1,066 separating vectors from the matrix entries, checked multiset containment in the new program and verified that all 1,013 extra rows have negative slack. This supplies no upper certificate for the sweep. Both Signed programs have 39,934 columns and 11,442 homogeneous equations, with 43,620 and 44,633 inequality rows respectively. The two dual files must be evaluated in their own row order because new rows are interleaved.

## Derivation of the residual charge

Let T be square normalization, E the equation rows and A the inequality rows in nonnegative form. With denominator D, normalization coefficient b, signed weights h and nonnegative weights w, form

\[
r=D e_y-bT-E^\top h-A^\top w .
\]

Then \(Dy\ge b+r^\top x\). The objective used by the certificate is y. The 10,000 in the emitted cost is a scale in the budget rows and does not multiply the y coefficient in this identity. The signs in the archive's residual are reversed relative to r. For \(y\le1\) a valid payment is

\[
L=\max\big(0,\max_{i\in\mu}(-r_i/T_i)\big)+\sum_{i\notin\mu} C_i(-r_i)_+ .
\]

The floor is \(\min(1,(b-L)/D)\), covering the other case as well. Each non-square cap is one except for the 84 path auxiliaries, with cap 10,000.

The checker derives these caps on the actual integer rows.

- The 722 ordered-square representatives summed over the spectator count collapse into 226 classes using only literal equalities between the four-term sums. On these classes the square expansions of the old one, q, Q, o, a, h, f, sigma, ft, fh and h1 all have coefficients between zero and the normalization coefficients. The expansion of p is exactly the all-vacant square. The row zCap gives \(z\le p\).
- The count table totals \(1-q\). The old scalar U is a weighted sum of these masses with weights in [0,1]. It is distinct from the new table called U.
- For each additional table the checker computes the multiplicity of an ordered event from its symmetry orbit. It uses one for each whole orbit mass. It solves a rational linear system and checks the resulting exact linear combination of actual equations equating the child's total to its parent's total. Histograms, near, wing, bridge, vertex, X and seven match the square law. Cube and shared match wing, J and R match X, and U matches R. All multiplicities are positive.
- Energy gives floor ≤ y. In each path budget the other terms aside from 10,000 y are nonpositive, with coefficient −1 for each included slack. The budgets cover all path auxiliaries.

As an optional refinement one may charge the maximum per unit of mass in each proved table, since its weighted total is at most one. The original sweep then gives \(y\ge0.3155165626794148467\). This refinement is unnecessary for the printed result.

## Which previous arguments enter

I set every multiplier named path and pathmargin to zero and recomputed the same residual. Every slack coefficient then vanishes exactly. The caps on the other coordinates are proved without the path rows. Thus those rows and variables can be removed altogether. The initial result remains \(y\ge0.3155138470224272592\). For the sweep this shorter certificate proves

\[
 y\ge0.3155165603950069317,\quad
 u_L(6)\ge0.470979856158234,\quad
 y/(72t^6)\ge0.770076084034933 .
\]

These are downward roundings. In the original sweep most of the loss, about \(1.93833\times10^{-8}\), comes from the old auxiliary coordinates.

Both Signed dual files use exactly four parametrized rows from the old and starMetric families. Indices below start at zero in the inequality list, excluding the homogeneous equations.

| Index | Test | Parameters |
|---:|---|---|
| 12761 | Star filter | k = 3, b = 0 |
| 12796 | Conditional rotated bound | x = 28/25, u = 17/10 |
| 12831 | Star metric with exact fundamental pairs | 0.24696, 0.00834, 0.00272, 1.29915, 1.17940, 0.49952, 0.90447, 0.34135, 0.08928, 1.20406 |
| 12835 | Star metric with exact fundamental pairs | 0.27462, 0.00449, 0.05474, 1.33446, 1.26538, 0.49174, 0.87835, 0.33527, 0.09523, 1.25406 |

The last two lists follow Star's order \((x,y_1,y_2,g,\alpha_a,b_a,b_c,\theta,g_1,\alpha_c)\). I independently reconstructed every nonzero coefficient of these four rows, comparing by positive scaling. In the metric rows the exact adjacent and opposite fundamental masses replace the coarse estimates. The slopes are positive and neither row uses the missing higher mass correction. The old objective, mark, propagate and other interval-specific multipliers are absent. Older analytic identities, marginal equations and newly conditioned filter inequalities remain relevant. No signed lower certificate depends on importing an earlier numerical optimum.

## Scalar audit and scope

I multiplied the Laurent polynomial \(\sum_i(z_i+z_i^{-1})\) successively on the torus with \(z_1z_2z_3=1\). Exponent triples differing by a common shift, permutation or simultaneous reversal have equal coefficients. Multiplication by the Weyl alternant extracts a multiplicity by six signed terms. At order j the sum of dimensions with multiplicity is \(6^j\). This bounds the remaining exponential series and the j-weighted series by geometric tails after order 133. The independently calculated intervals include

| Quantity | Lower | Upper |
|---|---:|---:|
| t | 0.422531739649983468165 | 0.422531739649983468166 |
| t′/t | 0.153551738928099163997 | 0.153551738928099163998 |
| 72 t⁶ | 0.409721282008570726924 | 0.409721282008570726925 |
| Target plaquette | 0.485445154978249613485 | 0.485445154978249613486 |

The check covers the old Taylor multiplicities through order 36, coefficient and weighted coefficient enclosures through degree 60 at six, all 1,716 nontrivial finite filter blocks, the stated large-degree scalar tests, the low-label costs, rotations, projection penalties, truncation bounds, and the three weighted path constants by dominance. The separate scalar checks assume the analytic inequalities that reduce infinite tails and Fourier blocks to the listed numerical comparisons.

The programs below are standard-library Python 3.10+ and use the extracted Signed bundle as input. Run from the directory containing this report and replace ARCHIVE with the directory containing Signed.tex. Logs are included.

~~~sh
python3 -B six.py ARCHIVE
python3 -B active_star.py ARCHIVE
python3 -B residual.py ARCHIVE
~~~

The residual calculation uses the archive's emitted matrices and Gram index enumeration as inputs. It independently checks their arithmetic, including the Joint path ablation and prior feasible vectors. It does not independently derive every matrix family from the physical model. The scalar program is independent through the final comparison to the archive. I inspected earlier interval rounding and dual conventions, including the lower denominator for the marked row, but have not independently regenerated every off-endpoint interval row. No solver status enters these conclusions.
