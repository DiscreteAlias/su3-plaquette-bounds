# One matrix measure for two opposite faces

At $b=32/5$ take the [two opposite faces](opposite36.md) of one fixed reflection plane that share the time link. Their centered traces are $z,t\in[-1,1]$. Let $f(z)=\exp(b(1+3z)/4)/c$ with the single-face Haar normalization $c$. For the [conditional axial vector](boundary35.md) $\psi$ introduce

$$
 dM(z,t)=\mathbb E\left[
 \frac{\psi\psi^*}{f(z)f(t)}\,{\bf1}_{(z,t)\in d(z,t)}
 \right].
$$

This is a positive matrix measure by the [reflection argument](delete35.md). Simultaneous charge conjugation makes the measure real and block diagonal in the same two bases of dimensions 5 and 2. Reflection exchanging the opposite plane faces preserves the axial labels. Equivalently one can symmetrize in the traces when matching symmetric data.

## The joint constraints

Write $h=(1,z,z^2,f(z))$ as a vector of functions and put

$$
 H_{ij}(z,t)=\tfrac12\big(h_i(z)h_j(t)+h_j(z)h_i(t)\big),\qquad 0\le i\le j\le3 .
$$

All ten matrices $B_{ij}=\int H_{ij}\,dM$ are measured. In the ordered vertex table fix the first two slots to $a,\bar d$ and the next two slots to $k,l$. Sum out the last two slots to obtain $C_{adkl}$. Let $R_{ik}$ be the [coefficients for one face](boundary35.md) expanding $h_i/f$ in its seven labels, with $R_{3k}=1$. Then

$$
 B_{ij}(a,d)=\sum_{k,l} C_{adkl}\,
 \tfrac12(R_{ik}R_{jl}+R_{jk}R_{il}).
$$

The expansions occur on two different faces. All products use the same 1,523 masses and include the off-diagonal entries. The four observables with one index 3 recover the [exact one-face problem](exp36.md), since weighting the second trace by $f(t)$ and integrating gives the one-face measure. The six other observables include the joint quadratic products. The [earlier failed square](opposite36.md) uses only three linear combinations of entries of this larger array.

After congruence by the two parity bases, there are $10(15+3)=180$ scalar matching equations. In each sector one may use arbitrary nonnegative combinations of columns $(H_{ij}(z,t)vv^T)_{i\le j}$. Indeed, the generators with unit $v$ form a compact set with trace one in the first slot. The normalized integral belongs to their compact convex hull by spectral decomposition, or equivalently by testing every separating linear functional. The zero measure is allowed. Conversely each column is realized by a symmetric pair of positive rank-one atoms. A representation supplies **every** higher mixed moment by integration, even though only the ten matrices above are measured. It is unnecessary to truncate a bivariate moment sequence.

## A price valid on the entire square

For two lists of symmetric matrices $Y_{ij}$ require separately in each sector

$$
 F(z,t)=\sum_{i\le j} H_{ij}(z,t)Y_{ij}\succeq0
 \quad\text{for every }(z,t)\in[-1,1]^2 .
$$

The sum of the trace pairings of the prices with the measured matrices is nonnegative by integration. Conversely such inequalities separate every point outside the matching cone, since the compact generating set above is bounded away from zero in the first slot and the cone is closed.

The [checker](../src/two37.py) proves strict positive definiteness of each submitted price. It first checks every leading minor at $(-1,-1)$. It proves that the determinant stays positive on the entire connected square, so no eigenvalue can reach zero. This sufficient certificate can be inconclusive for a price with an exact zero.

Set $x=(z+1)/2$, $y=(t+1)/2$ and $w(x)=\exp((48x-16)/5)/c$. Expand the determinant of $2F$ by signed permutations. For a matrix of size $d$ it is a bilinear expression in the bases on the two axes

$$
 x^a w(x)^r,\qquad 0\le r\le d,\quad 0\le a\le 2(d-r).
$$

The factor two clears the symmetrization. The integer determinant coefficients retain cancellation between the off-diagonal terms.

On a closed cell write $x=(i+s)/g$, $0\le s\le1$. Each basis function is $(i+s)^a g^{-a} w(i/g)^r\exp(48rs/(5g))$. Enclose the endpoint weight with the degree-90 exponential series and its absolute geometric tail. Compute $c$ with the [character sum](../src/coef19.py) through order 88 and its tail. For the last exponential use the positive series through $N=37-a$ and add to the upper constant term a tail at most

$$
 \frac{\lambda^{N+1}}{(N+1)!}\frac{1}{1-\lambda/(N+2)},\qquad \lambda=48r/(5g).
$$

Clear the common precision $10^{48}$ by rounding outward. Multiply by the nonnegative binomial coefficients and convert to degree-37 Bernstein form. For the power $s^j$, the coefficient at index $k$ is $\binom{k}{j}/\binom{37}{j}$, taken as zero for $k<j$. For positive determinant coefficients multiply the lower polynomials on both axes. For negative coefficients multiply the upper polynomials. Positivity of every tensor Bernstein coefficient of this lower polynomial proves positivity on the whole rectangle. Start with $g=4$ and bisect both axes if needed. Symmetry covers the exchanged rectangle.

Finally lift the prices back to the seven labels, use directed interval endpoints for the character products and round each vertex coefficient upward after division by the orbit size. Two accumulation orders must agree. The replay rejects a test matrix positive at every corner and indefinite at the center.

## First certificate

The [first price](../data/first37.zip) uses 43 and 31 terminal rectangles, counted up to interchange. The [numerical search](../price37.py) replaced the earlier one-face price and released 20 multipliers supported on the vertex coordinates. It also used the exact marginal identity for their total mass. The other prices supplied a fixed budget. Two zero entries preserve the positions of the previous one-face rows in the replay.

Both integer evaluations give

$$
 y_{\rm charge}\ge\frac{39709519004329921091130}{100000000000623779418343},
 \qquad u_L(6.4)>0.50248344269722 .
$$

This is a conditional physical bound under the [analytic assumptions](README.md). Its floor lies inside the [one-face bracket](solution36.md). By itself it cannot establish a strict increase of the relaxation's optimum.

## Strict increase after readjustment

Let $m_2$ denote the infimum of $t_-+\Delta_-y_{\rm charge}$ over the 170,833 original comparisons, all 10,570 signed equations, the normalization, nonnegative variables and the two-face program above. Let $m_1$ denote the corresponding one-face value with the [exact exponential](exp36.md). Then

$$
m_1<0.50248348788262<0.50248352130064<m_2,\qquad
m_2-m_1>0.00000003341802 .
$$

The first inequality is supplied by the old feasible point. The last strict lower endpoint follows from the [wider certificate](../data/wider37.zip) with

$$
 y_{\rm charge}\ge\frac{19854788061584447208526}{49999999999564549916125}.
$$

This excludes a whole interval of objective values irrespective of how any measured or auxiliary variables change. The upper endpoint for $m_1$ concerns that relaxation alone. The physical claim is conditional on the [analytic arguments](README.md).

### How the price was found

The [optional search](../refine37.py) alternated a linear price fit and a joint matrix fit six times. The linear fit allowed changes on 4,415 earlier multiplier indices including the normalization. It used provisional support directions from the preceding fits. The last matrix fit also adjusted 25 prices supported on the vertex coordinates. The verifier discards the provisional directions. It checks the final submitted price on 58 and 36 terminal rectangles up to interchange, then checks its 1,523 projected coefficients in two ways.

The [saved numerical state](../search/wider37.npz) records the chosen indices, proposed linear prices, final vertex subset and the two-face proposal. Its conversion uses the exact total-mass identity from normalized equation 0 and equations 1092 through 1140. It transfers a uniform slack on the vertex columns to the unit and pays any remaining positive auxiliary entries by directed integer repair. The replay inserts zero prices on the two previous one-face rows and the first two-face row. The resulting proof uses 156,701 positive inequality multipliers. Restrictions on the numerical search affect discovery only.

## All signed equations in the price search

The [broader calculation](../search/broad37.npz) releases 65,763 earlier prices, including those of all signed equations and the normalization. The numerical proposal also uses three supporting rows. It stops at its limit of 110 interior-point iterations with a relative gap of about $5.74\times10^{-6}$. The matrix fit adjusts 22 vertex prices. All provisional supporting rows have zero weight in the final proof.

The [certificate](../data/broad37.zip) uses a fresh pair of matrix prices. They pass on 54 and 34 rectangles up to interchange. Both evaluations of the 156,682 positive inequality weights and the signed coefficients give

$$
y_{\rm charge}\ge\frac{39709706893069550050016}{100000000001312781581215},
\qquad m_2>0.50248370125505,\qquad m_2-m_1>0.00000021337243 .
$$

The increase uses the old **upper** endpoint. Subtracting the previous certified lower bound instead gives the improvement of the certificates, which need not equal the change of the infima. No optimality of any numerical price fit is assumed.

## Full joint refit

The [numerical solve](../solve37.py) uses a single optimization problem. Its 46,052 original coordinates, including all 1,523 vertex masses, can readjust. There are 10,570 signed equations, one normalization and 170,833 earlier inequalities. The two parity sectors add 150 and 30 equalities on the same masses. Every diagonal and off-diagonal entry of every $B_{ij}$ participates. The one-face constraints follow by taking the weighted marginal.

To find a feasible point, the search uses 7,808 nonnegative weights on proposed columns. Each column is the symmetrized mass at a pair of traces in a particular rank-one matrix direction. This makes a numerical linear program with 53,860 columns and 181,584 rows before removing empty columns and presolving. The [saved trial](../search/trial37.npz) includes all coordinates, all multipliers, and the pairs and directions. The solver drops small entries at about $10^{-12}$ during discovery. The proof rebuilds the original coefficients.

The old point only helps select trial directions. The finite support used for the search can raise the optimum. In particular **a dual of that finite search alone gives no lower bound for the continuous problem**. Every lower price in this calculation must pass the square test above. Feasibility at any specific support, in contrast, gives an upper bound for $m_2$ once the true coefficients are checked.

The numerical run stopped after 137 iterations with an imprecise interior solution. The solver reported an unknown final status, a relative gap of about $6.51\times10^{-7}$ and no crossover basis. Its approximate score was 0.50248481662624. Some entries and row residuals were negative. The numerical point by itself is insufficient for a feasibility claim.

### Continuous price after the joint fit

The [price search](../refit37.py) takes linear multipliers from the full trial and the two earlier fits. After normalizing the charge coefficient, it optimizes their mixing ratios, 33 vertex prices and both sets of symmetric matrix entries. The numerical separation step uses local minimization from a mesh on the square. This is only a way of proposing certificates. One earlier proposal missed a negative region in the odd block. The determinant check rejected it.

The [saved price proposal](../search/refit37.npz) and the [verified integer certificate](../data/full37.zip) give a price positive on the entire square using 49 and 94 terminal rectangles up to interchange. The replay checks all 1,523 projected coefficients and gives zero price to all five earlier supporting rows. Two integer evaluations with 156,707 positive inequality prices give

$$
 y_{\rm charge}\ge\frac{39710403428099494582092}{100000000000381312507205},
 \qquad m_2>0.50248465977416,
 \qquad m_2-m_1>0.00000117189154 .
$$

This proves a strict change in the infimum using the one-face upper bound. Under the [analytic assumptions](README.md) it also proves $u_L(6.4)>0.50248465977416$.

## Measuring the change in the minimum

The [two certified feasible points](../data/point37.zip) give successive strict upper bounds on $m_2$. Together with the square certificate the result is

$$
\boxed{0.50248465977416 < m_2 < 0.50248478340765},
\qquad
\boxed{0.00000117189154 < m_2-m_1 < 0.00000135756643}.
$$

The width of the first interval is $0.00000012363349$. For the second interval subtract the [one-face endpoints](exp36.md) in reverse order. These upper bounds apply only to optimization problems. In particular they say nothing about a physical upper bound on the plaquette.

### Two feasible points

The trial has 20 negative entries. The [sparse correction](../correct37.py) operates on the 46,052 original coordinates. It minimizes a weighted sum of absolute changes, adding inequalities as needed. The numerical search took 15 passes. The last pass used 1,452 inequalities in addition to the imposed signed relations, the normalization, the variable bounds and the previously identified tight relations. The saved [free-coordinate correction](../search/correction37.npz) is interpreted as dyadic data. Substitution in the original integer relations yields a rational point $x$ differing from the original trial by less than $3\times10^{-12}$ per coordinate after normalization.

The initial dictionary did not yield a certified basis in the first attempt. The [second search](../segment37.py) generates extra directions by fitting positive matrix blocks at trace pairs along the segment back to the old one-face point $x_1$. Let $z_*=(39x+x_1)/40$ in normalized coordinates. This combination changes all entries by the same interpolation rule. It is essential to fit the measure again, since $x_1$ itself fails the joint test. The replay checks all 46,052 entries of the identity. Both rational points are strictly positive, satisfy all signed relations, have 460 tight comparisons among the original 170,833, and strictly satisfy the six additional price inequalities.

| Point | Strict upper bound on its score | Certified lower margin on each even weight | Certified lower margin on each odd weight |
|---|---:|---:|---:|
| Repaired trial $x$ | 0.50248481662624 | $4.3\times10^{-9}$ | $7.03\times10^{-8}$ |
| Interpolated point $z_*$ | 0.50248478340765 | $1.29\times10^{-8}$ | $7.39\times10^{-8}$ |

The exact charge at the second point is

$$
 y_{\rm charge}(z_*)=\frac{30724505999007219796375013855230361106841}{77371252455336267181195264000000000000000}.
$$

### Certifying the measure

The [restoration](../restore37.py) first repairs the shared coordinate vector, using exact substitution for signed relations and a correction in the remaining coordinates. The [verifier](../src/upper37.py) checks that rational point against the entire original list. It then rebuilds all 180 targets from this same point by assigning orbit masses to ordered labels, summing the spectator pair and applying the two congruences. Signed entries use outward bounds in both directions.

In one sector, let $T$ be the square matrix of columns from the [certificate](../data/point37.zip) and $b$ the measured vector. There are 150 columns in the even block and 30 in the odd block. Both locations and directions are rational. The two exponentials, their normalization and the label coefficients are enclosed with rational operations. With $P=10^{48}$ the replay gives integer endpoints

$$
 A\le PT\le H,\qquad l\le Pb\le h.
$$

For positive trial weights $w/D$ and an approximate inverse $R/D$ set $U=PD$ and $J=|R|(H-A)$. The verifier forms

$$
 \eta=\left\|\,|U I-RA|+J\,\right\|_\infty,\qquad
 e=\left\|\,|R(Dl-Aw)|+|R|D(h-l)+Jw\,\right\|_\infty .
$$

Here absolute values are entrywise and the matrix infinity norm uses row sums. The bounds give $\|I-RT/D\|_\infty\le\eta/U<1$. Thus $T$ is invertible. The exact weights satisfy

$$
 \|T^{-1}b-w/D\|_\infty\le\frac{e}{D(U-\eta)}<\frac{\min w}{D}.
$$

In particular all weights are strictly positive for the exact exponential. Take the direct sum of the two measures on the union of their supports and undo the congruence. Splitting each weight equally between $(z,t)$ and $(t,z)$ realizes the ordered products. This construction supplies every higher mixed moment from the same measure, including moments never used to fit the objective. It does not assert that the measure comes from a Wilson ensemble.

### What further moment tests can change

The same measured data admit a continuous, everywhere positive definite matrix density. Replace each pair of point masses by equal continuous probability bumps on the square near the two locations, using one-sided bumps at the boundary. Keep its positive rank-one direction. As the radii shrink, the two column matrices converge to the invertible matrices just certified. Subtract the measured moments of a sufficiently small positive constant identity density from the two right-hand sides. By continuity of matrix inversion the perturbed systems still have strictly positive weights. Restoring the constant density and undoing the congruence proves the assertion.

Thus any tightening that keeps these measured data and follows solely from positivity of this joint measure at additional orders still admits the point. A further bound above its score must involve information beyond those requirements.

A [square involving a third plane face](third37.md) already excludes both points. That additional condition is outside the program defining $m_2$.
