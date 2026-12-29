# Common refinement and additional estimates

## Enforcing the common refinement

A half-cell is a pair $(g,r)$ with $g$ a histogram of three labels, $r$ a binary mask of length three and $g_0+\sum r=3$. The numbers for vacancy counts $0,1,2,3$ are $10,18,9,1$. They give 38 half-cells and $38^2=1,444$ ordered pairs. The two reflection actions respect these joint cells. Projection to an exterior alphabet sums disjoint events, and applying the same aggregation on the two halves is a congruence. The joint cell keeps positions of vacancies and the signed histogram. It need not specify which occupied position carries each sign.

The free-law search changed the measured marginals along with the amplitudes. A single nonnegative law covers $7^4\cdot1444=3,467,044$ atoms. For the 285 square words in which either opposite pair is equal to a common member of $\{0,+,-\}$, 411,540 masses are stored through 52,576 symmetry representatives. These are complete fibers of 87 coarse words. For each other word and pair of half-cells use the conditional product

$$
 \mu(w,g,r,h,s)=
 \frac{Y(w,k,l)\ R(\bar w,r,s)\ J(\bar w,g,h)}
 {X(\bar w,k,l)^2},\qquad k=g_0,\quad l=h_0 ,
$$

where $\bar w$ here means coarse binning of the square word. Both marginal sums and positivity of each denominator are checked. Summing any two of the three conditional factors recovers the third, giving the remaining 3,055,504 atoms. This completion uses conditional independence only to exhibit a feasible extension. No such assumption on the Wilson measure enters the lower bound.

For each geometry there are 12 reachable single-link input/output channels from the six resolved inputs. The two arrays have $2\cdot1444\cdot12^2=415,872$ ordered entries. The files store 103,572 signed integers in units $10^{-27}$. The two axes act on the same numbers. Leg transpose, simultaneous reflection, positional reversal, conjugation of the mass table and the appropriate interchange of marks and exteriors are checked.

| Conditions on each witness | Number of matrix tests | Orders |
|---|---:|---|
| Leg inputs including the seventh bin | 1,493 | 7 and 38 |
| Leg amplitudes | 1,588 | 12 and 38 |
| Leg sums minus $\theta P$ | 1,480 | 6 and 38 |
| Leg full spectral comparison | 1,444 | 12 |
| Leg marginal comparisons | 72 | 38 |
| Mark inputs, amplitudes, subtracted sums and full spectral comparison | 4 | 266, 456, 228, 456 |

These 6,081 positive matrix tests are additional to the inherited checks. Marks also obey entrywise signs on the raw and subtracted arrays and 103,968 retained-branch scalar comparisons. For legs the two cuts give separate slices. Imposing a full combined leg matrix would require another argument. The test does not impose arbitrary fixed-mark PSD slices for every unused square word.

For exact fusion channels set

$$
 W_{ij,AB}=\frac{d_A\lambda_i}{3d_i\lambda_A}\frac{d_B\lambda_j}{3d_j\lambda_B}.
$$

Weights for indistinguishable output pairs are added. For every ordered output and exterior pair Bessel gives $\sum D^2/(PW)\le m$, with the sum over incident inputs. Zero inputs force zero amplitude by continuity. The checker rounds each cost upward using the lower coefficient endpoint. There are 70,756 budgets per geometry. Cauchy–Schwarz preserves them under projection. An explicit second check sums the arrays back to $Y,R,J$ and tests both original geometries, including the 800 amplitude identities per geometry and the tied costs.

The two arrays agree on 1,444 vacuum amplitudes and on all 144 sums over the exteriors by quarter-turn symmetry. The exterior event generally changes under a quarter turn, so only the summed relation is used there. For the shared output $++++$ in each cell count the vacuum once, add the four single-adjoint charges and the maximum of the two double-adjoint charges. Distinct occupied vertex sets are orthogonal. The two double-adjoint trials have the same vertex sector and the two separate Bessel bounds imply the maximum. Charging their sum lacks justification.

| Exact interval for restored $y$ | Peak leg charge | Peak mark charge | Peak shared charge |
|---|---:|---:|---:|
| $(0.4899104010021225957999,0.4899104010021225958000)$ | 0.997729 | 0.998105 | 0.997388 |
| $(0.4920862779830435063287,0.4920862779830435063288)$ | 0.997728 | 0.997844 | 0.997327 |

Peaks are displayed rounded up. Acceptance uses integer comparisons. For smaller matrices the verifier uses a scaled Schur elimination and subtracts a diagonal allowance for every rounding error. For larger matrices it scales by an integer diagonal, rounds down, and subtracts the matrix order from the diagonal. A floating Cholesky proposal is converted to an integer factor. Its Gram matrix is computed in bounded limbs. The remaining integer matrix must be strictly diagonally dominant with positive diagonal, or the check falls back to the Schur method. The charge-tail repair and coefficient restoration are checked separately. These checks use no floating eigenvalue threshold for acceptance.

## Two additional sources of lower bounds

### Retained representations

The direct analysis proves fourteen affine supports $D_B+bC\ge aP$, where $D_B$ is summed over the other output. They hold as exterior matrices for leg trials and as scalars for mark trials. In particular

$$
 D_{3\to6}\succeq 2\lambda_6 P,\qquad
 D_{\bar3\to8}\succeq(8\lambda_8/3)P .
$$

The other supports are for $3\to\bar3$ and $\bar3\to1$. The scalar consequence for $p=\Pr(0,-,0,0)$ and $m=\Pr(+,8,+,+)$ at a fixed exterior is $p\le21m$. The first mark can only produce $+$, and the squared amplitude is bounded by $8pm/(9\lambda_8)$. The signed histogram ratio $p/(21m)$ exceeds 1.53406 on the incoming law, even with the full higher bin on the right. A separate double-octet argument gives $p'\le118m'$ for $p'=\Pr(-,-,0,0)$ and $m'=\Pr(8,8,+,+)$. The corresponding ratio exceeds 1.88606. This last comparison was checked separately and was not used in the lower certificate.

### Exchanging space and time

For fixed mark inputs $i,j$ and exterior pair, write $P_{ab}$ for the measured mass with legs $a,b$, $p_s=\sum_a P_{as}$ and $q=P_{00}$. Resolve the **spatial** insertion face into its dualized character contributions $A^s$ on the two legs. Reflection gives $A^s\succeq0$ and $\sum A^s=P$. After summing both legs, exchange $x$ and time and apply charge conjugation. The mark and exterior labels are restored and $\mathbf1^\top A^s\mathbf1=p_s$. This exchange preserves the exterior. Applying it to all four unsummed square labels would be invalid.

Let $g_s$ be lower bounds on the dual spatial gap $t(a_{\bar s}-3t)$. In seven-label order use $0,0.15344,0.21632,0.31050,0.47025,0.36185,0.46464$, taking the minimum for merged bins. Expansion of the positive forms at $e_0-c\mathbf1/(z+g_s)$ with weights $z+g_s$ gives, for $z>0$ and real $c$,

$$
 C_{00}\ge B=(\theta-z)q+2c p_0-c^2\sum_s\frac{p_s}{z+g_s}.
$$

Here $C_{00}$ denotes the total insertion with both legs vacant at the fixed marks. For vacant marks let $r$ be the mass with first leg vacant and second occupied and $d$ that with both occupied. Taking $z=0.37,c=0.267$, the uniform gap $0.15343$ and an upper tangent to $\sqrt{q m}/t$ gives $4q+3r\le2d+61m$ with $m=\Pr(+,+,+,+)$. There are five ordered failures of this short inequality on the incoming law. Optimizing the split-gap single-input test gives 64 failures out of 4,752 at the three measured resolutions. A stronger relation after summing one leg is available separately. Its additional prices were not imposed in this solve.
