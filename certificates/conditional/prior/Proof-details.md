# Additional details for the conditional comparison

These details explain pages 4–6 of the research note. All masses include the displayed conditions. No division by an event probability is needed.

## From ordered patterns to the signed tensor

Order the six faces in three opposite pairs. Use the orientations induced by the boundary of an oriented three-cube. Reflection in the midpoint plane normal to one axis exchanges the two interior faces. The orientation induced on the image face is reversed, so conjugating the half-function puts the same class label on the paired face. The four crossing faces need not have equal labels. Each carries its own positive kernel. This proves the order-four matrix condition for each fixed choice on the crossings. The assignment is real by conjugating all link variables. An orientation-reversing isometry dualizes every label at once. Total conjugation allows us to remove that common dualization.

One identical opposite pair therefore implies a nonnegative integral, even with four other labels specified. Hold that pair fixed and sum an entire different pair out. All terms in the sum are nonnegative and the sum is a four-side probability. Hence each term is at most one. Any other entry is bounded in absolute value by a two-by-two principal minor. The affine encoding uses the old constant column to subtract one. Summing over the two cap labels recovers a square event with each higher bin expanded into every constituent label and the spectator count summed out. The program compares coefficients for all 34 representatives and for the cap variable separately. In particular a single active cap is counted on a specified side. The other cap may be active too.

## Conditioning and the two leg events

Fix the marks and either exterior histogram pair or the two exterior vacancy counts. Keep only the parallel exterior data. Each assignment amounts to specifying eight parallel projected temporal faces, with an untouched positive measure elsewhere. Reversing the marked or temporal axis reverses all eight orientations, so conjugation restores all eight labels. Swapping the axes exchanges the two remaining face pairs. Summing over assignments of the exterior data preserves positivity. There is no equality assumption on the two exterior histograms.

For the remaining two pairs use the binary count table in the note. A row indexed by the number of active faces on one specified pair is a positive Hankel matrix in the other pair. Thus $x,z,b,d\ge0$ and $c_1^2\le xb$, $b^2\le zd$. The sign of $c_1$ is immaterial. In particular $D=x+z\ge0$. Adding the three row matrices with weights $1,2,1$ shows that the two leg events obey

$$
\begin{pmatrix}p&S\\S&O\end{pmatrix}\succeq0.
$$

Testing $(l,-1)$ gives $l^2p-2lS+O\ge0$. This accounts for the fixed minor rows, where $l$ is stored in thousandths. For $l=1/2$ clear the denominator by multiplication by four.

## Directed insertion

Let $E$ prescribe the two parallel labels $i,j$, the two vacant legs and the fixed exterior event. Let $F_{rs}$ project onto the same exterior event with targets $r,s$ and two fundamental legs, all four central links oriented cyclically. Put

$$
T=K^{-1/2}M_{\chi_3}K^{1/2}E,\qquad
T_{rs}=F_{rs}T .
$$

The multiplication is the directed spatial square. The exterior multipliers cancel. Only the four changed links need inverses, and their fusion images are finite for each retained source. The real part of $\operatorname{Tr}(X^*XT)$ is the normalized integral with projected source and the inserted character on one intact cap. Indeed, cycling the diagonal operators gives $\operatorname{Tr}(H M_{\chi_3}K E)/\operatorname{Tr}(HK)$. Since

$$
\chi_3v=3t\,v+3ta(v-1)+[(\chi_3-3t(1+a))v+3ta],
$$

the positive residual kernel on page 5 gives $\Re\operatorname{Tr}(X^*XT)\ge3t(p+aD)$. The Wilson factor on that cap is retained in this pairing.

On a fixed parallel input $i$, the color projection onto $r\subset 3\otimes i$ has color trace $(d_r/d_i)I_i$ by equivariance and the trace of the projection. The trace is scalar before the input state is applied, so no independence between the inputs is assumed. Each of the two vacant legs contributes the orthogonality integral $\int U_{ab}\overline{U_{cd}}=\delta_{ac}\delta_{bd}/3$. The two contractions close the two different color traces. The inverse multipliers on the output legs contribute $1/t^2$ in squared norm. Consequently

$$
T_{rs}^*T_{rs}=\frac{w_{ir}w_{js}}{t^2}E,\qquad
w_{ir}=\frac{d_r\lambda_i}{3d_i\lambda_r}.
$$

As $T_{rs}=F_{rs}T_{rs}E$, the trace pairing is bounded in modulus by $\|XF_{rs}\|_{\rm HS}\|XE T_{rs}^*\|_{\rm HS}$. These factors are $\sqrt{P_{rs}}$ and $\sqrt{p\,w_{ir}w_{js}}/t$. Summing gives the printed comparison. Enlarging each target to its stored bin only increases this upper estimate. If several targets share a bin, each occurrence is counted. For $i=j=0$, $w_{0,3}=1/t$ and completing a square gives the single-target row, also when $p=0$.

## Rounding and projections

For multiple targets use $2\sqrt{p w P}\le vp+(w/v)P$ with a separate $v>0$ for each term. The cost side is enlarged by rounding the weights $w$ upwards. The source coefficient $6t^2$ is rounded down to $1.071198$. For the single target the source scale $9t^6$ is rounded down to $0.05121516$. The nonnegative $D$ permits rounding the coefficient down first. Then substitute $D\ge kS-k^2O/[4(1-k)]$, even if the right side is negative. Final coefficients in a row with sign $\ge0$ are rounded towards positive infinity in units of $10^{-10}$. All underlying event variables in these rows are nonnegative.

The added positional equations choose a wing uniformly. Its letter records the opposite class, two occupancies and the sole-leg distinction when available. The exterior consists of the other three ordered opposite bits and the indicator of six vacant exterior legs. The independent U-law construction sums away the other side. Its mass must equal the sum over four distinguished positions in the positional orbit divided by four. The 288 raw cells reduce to 120 distinct equations after clearing denominators and repetitions. This is a marginal identity. The conditional insertion argument never fixes that six-leg indicator.

## Scope of the last cuts

The last 1,902 linear tests consist of 74 four-wing directions, 39 signed tensor directions, 1 aggregated conditional comparison, 1,092 directions in the five older joint laws, 539 directed channel rows and 157 two-leg tests. Each direction is stored as integers. Every entry of the two new matrix families is tested at feasible witnesses using exact positive leading minors. Only finitely many directions from the older joint laws and finitely many channel weights are imposed. A counterexample to one of those omitted tests is a way to separate a feasible point, with no automatic conclusion about the optimal value.
