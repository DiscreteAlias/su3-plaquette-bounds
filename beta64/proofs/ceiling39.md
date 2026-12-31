# A ceiling for the full complex four-face program

At $\beta=32/5$ one and the same assignment passes every lattice row and has a common positive matrix measure for [all the prescribed complex moments](trace39.md). In particular the relaxation cannot establish the target $0.52776954201452$, even with an optimal choice of tests drawing only on this information.

The later [local overlap construction](overlap40.md) tightens the complex upper endpoint to 0.50591444607795 and explains how the last assignment below can survive a failure of its original matrix measure.

## Full comparison

Let $m_{\mathbb C}$ be the infimum in the joint complex program and $m_4$ its predecessor using real traces. Both use the same lower-endpoint score $\underline t+\underline\delta\, y$. The [lower certificate](trace39.md#repricing-after-a-joint-lattice-fit), [real four-face bracket](plane38.md#measuring-the-increase-after-readjustment) and the upper witnesses below give

$$
\begin{aligned}
 0.50249267916273 &< m_{\mathbb C} < 0.50624328543094,\\
 0.00000566267902 &< m_{\mathbb C}-m_4 < 0.00375801332969 .
\end{aligned}
$$

The target exceeds the upper endpoint by 0.02152625658358. These upper tests apply to the **relaxation only**. There is no claim that the feasible assignments arise from any Wilson lattice measure. In particular they do not disprove the desired physical lower bound.

| Witness | Upper endpoint for the score | Tight original inequalities | Positive matrix orbits |
|---|---:|---:|---:|
| [First full assignment](../data/firstcap39.zip) | 0.50902973517624 | 460 | 2,206 |
| [Second full assignment](../data/ceiling39.zip) | 0.50902972316420 | 460 | 2,206 |
| [One-tenth mixture](../data/blend39.zip) | 0.50837545249615 | 460 | 2,206 |
| [Further simultaneous refit](../data/refit39.zip) | 0.50624328543094 | 460 | 2,206 |

The smaller [projected ceiling](projection39.md) of 0.50251161630032 answers a different question. It applies when only 23 specified combinations of the nonvertex constraints are retained. These witnesses keep every original constraint individually.

## Exact check

Each of the first two files supplies the 46,052 integer coordinates $x$ and the 28 entries of each symmetric orbit matrix. The [verifier](../src/feasible39.py) takes $x_{2889}$ as the common positive denominator. It verifies nonnegativity, the normalization, 10,570 signed equations and 170,833 inequalities with the [linear checker](../src/benchmark36.py). All 321 further inequalities through the third complex certificate hold strictly. The checker also evaluates every later inequality, including all 158 from the subsequent lattice fit, giving 171,312 in total. It computes the charge $y=x_{2888}/x_{2889}$ and the rational score before rounding upward.

The normalized coordinates from 4,735 through 6,257, indexed from zero, are the only source of the vertex vector. Their sum is one. The [moment checker](../src/tensor39.py) uses these very integers to form every prescribed matrix by ordered character contraction. It compares all $7^4$ ordered products with a common collection of orbit matrices on actual points of the SU(3) trace region. The symmetry classes retain 4,068 within-sector and 1,800 between-sector entries. Both opposite pairs and both odd functions participate in the same computation.

For the second witness the directed error in each moment is below $1.54\cdot10^{-29}$. The [seven-node interpolation proof](projection39.md#exact-repair-of-the-moment-equations) bounds the correction to the unnormalized orbit matrices by $4401277242726/10^{37}$ in operator norm. The checker subtracts this margin and verifies every leading principal minor with integers. Hence one simultaneous exact correction exists, preserving strict positive definiteness. No lattice coordinate is changed by this correction.

## A tighter ceiling by changing every matrix

Let $x$ be the normalized second full assignment and $z$ the [real four-face point](../data/point38.zip). The new assignment is $(9x+z)/10$. The verifier combines the two denominators exactly and rechecks every comparison, including all the new complex inequalities. The linear score decreases by 0.00065427066805 at the displayed precision.

There is no admissible complex measure for $z$. Hence convex combination of the two earlier measures does not give this result. We [solved for new orbit matrices](../blend39.py) against the mixed assignment, allowing every matrix entry to move. The [file](../data/blend39.zip) contains just these matrices. The same directional error calculation gives a maximum error below $1.55\cdot10^{-29}$ and a sufficient orbit margin of $4424314483210/10^{37}$. All 2,206 guarded tests pass. The resulting ceiling also implies that even an optimal price in this program would leave more than 76.71% of the gap from the third complex certificate to the target.

## Further simultaneous refit

The next search lowered the trial charge cap to 0.403 and then allowed it to rise to 0.423. We let all lattice variables, slacks and matrix entries readjust again. The resulting numerical point still failed comparisons. To obtain a candidate with more room, we took a 55% share of a partially corrected proposal and 45% of the second full assignment. We then solved for new matrices and corrected the linear coordinates again. The resulting charge exceeds 0.423. The trial caps were search parameters only.

The [new assignment](../data/refit39.zip) gives a score below 0.50624328543094. Its maximum directed error is below $1.62\cdot10^{-29}$, and the required orbit margin is $4628395061777/10^{37}$. The same verifier checks all coordinates, rows, matching equations and guarded positivity tests. Even the optimal lower bound using this program leaves more than **85.16%** of the gap from 0.50249267916273 to the target.

## Why additional unmeasured products cannot remove the ceiling

The representing measure already supplies higher moments of every order on $D^4$. Even requiring an everywhere positive definite continuous density in the four complex trace variables is insufficient. Here is a construction.

Let $\nu$ be the pushforward of Haar probability under the trace map on SU(3). It has full support on $D$ since the trace is continuous and surjective onto $D$, and every nonempty open subset of the group has positive Haar mass. For each node $a$ used by the certificate take the probability density relative to $\nu$ proportional to

$$
 k_{a,n}(\chi)=\left(1-\frac{|\chi-a|^2}{40}\right)^n .
$$

It is strictly positive on $D$ since $|\chi-a|\le6$. The normalized kernels converge weakly to the point mass at $a$. For any fixed neighborhood, the maximum outside a small ball is strictly smaller than the minimum on a ball of half the radius, and the latter ball has positive mass. This also works at boundary points and cusps.

Replace each ordered point mass by the product of its four normalized kernels with the same matrix coefficient. All measured entries converge to their prescribed values. On the seven chosen nodes the seven-by-seven matrix of integrated basis functions converges to the invertible evaluation matrix in the interpolation proof. Its inverse therefore stays bounded for sufficiently large $n$. Apply its fourfold tensor inverse, entry by entry, to the moment errors. The changes of the finitely many matrix coefficients tend to zero. Strict positivity of every corrected ordered mass in the original certificate gives a common positive margin, so all coefficients remain positive definite for large enough $n$. Averaging over both pair symmetries and simultaneous charge conjugation preserves the equations. The resulting density relative to $\nu^{\otimes4}$ is everywhere positive definite and polynomial in the real and imaginary coordinates.

Consequently a stronger argument must constrain the allowed extensions or add a measured relation. One possible test would require two overlapping reflection planes to agree on a common conditional matrix over shared links. Its effect is open.

## Simultaneous search

The [numerical search](../jointfit39.py) uses every original coordinate and the 171,154 comparisons available at that stage. The lattice equations, nonnegative slacks, a second copy of the vertex variables and matrix positivity are coupled by Douglas–Rachford iteration. The matrix step projects onto all 5,868 matching equations with the two parity maps from the [complex measure search](../complex39.py). It uses 2,206 orbit sites for finding feasible points. Restricting the support that way can give an upper witness. It cannot justify a lower bound on the continuous program.

For a large scaled inequality matrix $T$, let $D$ have diagonal entries $\sum_i |T_{ij}|\sum_k |T_{ik}|$. Cauchy–Schwarz gives $T^TT\preceq D$. Appending a free output with map $(D-T^TT)^{1/2}$ reduces the normal matrix for the two outputs to the diagonal $D$. The code keeps the input of this free output and applies its Gram matrix implicitly. Later passes put the largest violations into the sparse linear solve and use Anderson acceleration. Every remaining comparison still enters the iteration.

The [restoration](../finish39.py) reserves the vertex coordinates when eliminating the signed equations, using one of them for normalization. It solves for changes in the other free coordinates, adds failed comparisons, and reimposes the equations by rational substitution. Finally it recalculates the orbit matrices for the fixed normalized vertex masses. The first two witnesses used a numerical charge cap of 0.5. Neither numerical convergence nor an optimizer status is used by the proof.
