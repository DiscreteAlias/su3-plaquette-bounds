# Review of simultaneous output pricing

I checked the positive-output simultaneous inequality in `charge.py` against the transfer argument, the recorded price rules, and the exact multipliers. The arithmetic and the shared-output multiplicities pass. The tests use distinct **ordered** input pairs, the same positive output sign, unchanged exterior conditioning, and two initially vacant legs.

## Shared targets and the coefficient

The trial for source \(s\) and fine output \(f\) is \(Y_{sf}\) in the analytic review. Cycling the right projections around the Hilbert–Schmidt trace removes different fine outputs. At a common output, the initially vacant legs contract the two color-index pairs independently, with a factor \(1/3\) from each leg. Each surviving mark operator intertwines both left and right translations. For distinct irreducibles it vanishes, and for coincident inputs its scalar is \(d_I/d_i\). This identity is applied inside the cyclic trace before any assumption on the environment. It proves the needed orthogonality even if the environment mixes source irreducibles.

For physical ordered output bins \(Q\), expand
\[
\sum_Q c_Q\left\| BQ-\frac{t}{c_Q}
\sum_{s,f\subset Q} h_s Y_{sf}\right\|^2\ge0 .
\]
Use the same \(h_s\) over all outputs of an input, since only the sum of its pairings has the stated lower bound. The cross term gives \(2t\cdot3t\), and the squared trial term cancels \(t^2\) against the two vacant-leg eigenvalues. This yields
\[
\sum_Q c_Q P_Q\ge
6t^2\sum_s h_s(p_s+G_s)
-\sum_s h_s^2p_s\sum_{I,J}\frac{w_{iI}w_{jJ}}{c_{Q(I,J)}}.
\]
Every ordered output bin occurs once on the left. Equal stored probabilities can correspond to disjoint physical bins, in which case their prices add. Contributions of different fine paths to a common bin add on the cost side. Every positive-amplitude reachable bin has positive price. The implementation enforces distinct ordered input indices. It allows coincident stored input columns, as required by simultaneous conjugation and exchange.

## Spectral and support checks

The independent Weyl-alternant Taylor calculation verifies the directed and mean gains through Dynkin degree eleven and checks the constants in the degree-twelve tail argument. The smallest finite gain margin exceeds \(1.77699\times10^{-8}\). The directed ratio uses the sum over \(3\otimes R\) for the conjugate cap insertion in the positive-leg pairing. Reading this ratio backwards would interchange the asymmetric gains. The exact input weights and their upward rounding agree in every channel of both tables. The lower prefactor 1.071198 is applied to the true nonnegative source before support substitution.

The price rows take \(m=\min g_i\), \(R_i=R\) in equation (4) of the analytic review. My independent check verifies \(R,\eta\ge0\), \(\alpha_i\ge m\) and \((\alpha_i-g_i)^2\le4\eta(\alpha_i-m)\) directly on the integers at scale \(10^7\). The common positive minimum gives a well-defined continuous endpoint for \(R=0\). Each single-leg term is counted once. The activity sum counts all ordered pairs, including both orders of distinct labels.

The discovery calculation in `prices.py` uses the upper root for the admissible \(\alpha_i\). Its derivative for the common support after setting \(R=mk/(1-k)\) agrees up to a positive common factor. The price update is the square-root stationary point at fixed amplitudes, and the amplitude update is the stationary point at fixed prices before practical clipping and rounding. Only the rational parameters passing the exact checks matter for the bound.

## Checks on the recorded rows

Each new row was expanded independently, using direct ordered cell indices, the weight lattice calculation, and exact integer ceiling division at scale \(10^{13}\). The comparison checks every net coefficient before and after primitive reduction and deduplication. Negative controls reject duplicated inputs, negative amplitudes, zero prices on a reachable output, and an invalid support parameter.

| Batch and labels | Raw rules | Ordered source terms | Shared-bin rules | Target alias rules | Distinct stored rows |
|---|---:|---:|---:|---:|---:|
| Third, J | 2,501 | 6,357 | 2,366 | 36 | 1,273 |
| Third, seven | 84 | 1,791 | 84 | 14 | 49 |
| Fourth, J | 2,458 | 6,408 | 2,356 | 36 | 1,251 |
| Fourth, seven | 86 | 1,897 | 86 | 14 | 50 |

Of the third batch's 8,148 source terms, 6,503 use positive \(\eta\) and 375 use \(R=0\). The 29,817 signed parameter constraints include 13,028 exact equalities. Thus validating the stored integer parameters is especially useful. The arithmetic also handles rows in which a source activity column coincides with a target column.

The fourth stage adds 400 simple two-input inequalities after the other rows. Taking unit prices on the three ordered outputs and \(h=9/100\) gives conservative input coefficients above 0.05030070 and 0.05113453. Both exceed \(1/20\), justifying the integer comparison with factor 20.

## Replay and scope

The following short command checks the simultaneous rows independently on a synthetic numbering of all J and seven-label cells. It imports the original generator solely for comparison. The long command rebuilds the original model, rechecks the projection budgets, then independently reconstructs every appended row in the stages and verifies their multipliers. It reuses the earlier Gram matrix entries and model generators. Both commands use Python with assertions enabled, without a numerical solver.

```sh
python3 -B axial/review/dual/simultaneous.py axial/work cascade/delivery axial/stages/batch3.gz
python3 -B axial/review/dual/later.py axial/work cascade/delivery axial/stages 4
```

The first two dual files carry the axial blocks. From the third stage onward the price packs begin after the common second-stage prefix. The fourth-stage pack contains both pricing rounds. To reproduce the fourth-stage model, append the simple two-input rows once at the very end. A future extension would need to account for these rows separately because `go4.py` appends them outside the serialized pack.

The full atlas has 1,676 orbits with multiplicities 12 singletons, 134 doubles and 1,530 quadruples. Including every orbit in the search and giving each orbit a positive multiplier are separate properties. Any later allocation proof using the two coarse gains in `allocate.py` covers all prices for those specific demands. A claim about all signed, enhanced cap demands would require further verification.

## Independent exact objective checks

I accumulated each sparse proof using integer arithmetic on the generated rows. The last two columns use the joint signed-face debit and projection reduction in `REVIEW.md`. The table entries are truncated toward zero.

| Stage | Inequalities | Selected | Positive weights | Original lower y | Revised lower y | Revised lower u |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 73,659 | 17,490 | 17,223 | 0.32305227109541 | 0.32305227109581 | 0.47213697764141 |
| 2 | 75,881 | 18,742 | 16,585 | 0.32316459127526 | 0.32316519745896 | 0.47215431768085 |
| 3 | 79,354 | 19,912 | 17,260 | 0.32367951894701 | 0.32368008759884 | 0.47223337995718 |
| 4 | 83,207 | 20,952 | 20,709 | 0.32402504436586 | 0.32402504436597 | 0.47228634866863 |

The third stage has 1,088 charged J price rows and 29 charged seven-label price rows. Using the original debit it falls just short of 79 percent of the target. With projected residuals it certifies more than 79.000067 percent.

The fourth stage has 9,932 weighted equations and 20,709 positive inequality weights, including 2,288 J price rows, 77 seven-label price rows and all 400 two-source rows. Its original debit is below \(4.90\times10^{-14}\). The projection method yields a signed upper bound on the residual of approximately \(-6.58\times10^{-14}\) in objective units. A negative upper bound is valid because the residual includes the unit coordinate and contributions from normalized tables. The simpler original debit already gives more than 79.08426 percent of the target.

The fourth-stage search selected 3,075 rows tagged `conditional6400` across all 1,676 orbits. Of these, 3,071 have positive weights, covering 1,675 orbits and 6,398 ordered matrices. The missing orbit consists of matrices 339 and 396, with both marks vacant and histograms 2001 and 3000 in either order. The same dual gives positive weight to inherited row 51,891, exactly the quadratic direction \((1,-1,-1,-1)\) on these matrices, and to row 36,078, the primitive direction from \((0,1,-1,0)\). Thus all 6,400 ordered matrices are represented when inherited conditional directions are included. All row and matrix indices here start at zero.

When running from the packaged directory that contains `family.py` and `charge.py`, the equivalent commands are

```sh
python3 -B review/dual/simultaneous.py . conditional evidence/d3.gz
python3 -B review/dual/later.py . conditional evidence 4
```

The signed debit in the fourth stage is negative. The inherited decimal formatter uses floor division and a nonnegative remainder, which can print a number between minus one and zero with the wrong integer part. Print the sign separately and format the absolute value. The rational computations are unaffected.
