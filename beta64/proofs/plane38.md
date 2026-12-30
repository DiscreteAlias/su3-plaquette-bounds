# The joint measure on all four incident plane faces

Use the [same reflection and orientation](delete35.md) at $b=32/5$. The plane data here consist of **all four fixed faces incident on the chosen link**, in opposite pairs $(z,t)$ and $(r,s)$. Other links on the plane are conditioned on and integrated out. We do not impose a joint distribution on all plaquettes at all lattice sites.

Write $x=(1+3z)/4$, $f(z)=\exp(bx)/c$ and $h(z)=(1,z,z^2,f(z))$. For the seven conditional axial labels $\psi$, take the positive matrix measure

$$
 dN(z,t,r,s)=
 \mathbb E\left[\frac{\psi\psi^*}{f(z)f(t)f(r)f(s)}
 {\bf1}_{(z,t,r,s)\in d(z,t,r,s)}\right].
$$

In the relaxation we ask for **one** such positive measure matching the data. Real parts suffice because the targets are real. Charge conjugation gives the [same two blocks](boundary35.md) of sizes five and two. Cross terms between the blocks vanish by symmetry. Within each block we retain every diagonal and off-diagonal entry.

## Matching the data

Use the ten symmetric products $H_i$ of [the two-face program](two37.md), indexed in lexicographic order from $0$ to $9$. Define

$$
 K_{ij}(z,t,r,s)=
 \tfrac12[H_i(z,t)H_j(r,s)+H_j(z,t)H_i(r,s)],
 \qquad B_{ij}=\int K_{ij}\,dN,\qquad i\le j.
$$

Exchanging the faces within either pair and interchanging the two pairs preserve the measured data. An invariant measure can therefore be used, by averaging over these eight permutations. Every one of the $4^4=256$ ordered products occurs in exactly one of the 55 orbits. For an invariant measure, each ordered integral equals its orbit average. The two blocks give $55(15+3)=990$ scalar matches, including $55(10+1)=605$ off-diagonal entries.

For each of the $7^6$ ordered tuples put its vertex mass divided by its orbit size in $C_{adklmn}$, conjugating the second axial index and using zero for absent orbits. Let $R_{\cdot k}$ be the coefficient column for label $k$ in the four expansions of $h/f$. Write $\mathcal K_{ij}$ for the same symmetrized product applied to four **vectors** of function values. The measured right-hand sides before the axial congruences are

$$
 B_{ij}(a,d)=\sum_{klmn} C_{adklmn}
 \mathcal K_{ij}(R_{\cdot k},R_{\cdot l},R_{\cdot m},R_{\cdot n}).
$$

Every equation uses the same 1,523 vertex coordinates. Integrating out the last pair with weight $f(r)f(s)$ gives the opposite-face measure, since $H_9=f\otimes f$ and the last row of $R$ is all ones. The other opposite pair is recovered by exchange. Integrating out just one face with its $f$ factor gives the three-face data used in the [earlier exclusion](third37.md). A representing measure also defines all higher mixed moments, including those unspecified by the matching equations.

Let $m_4$ be the infimum for the original linear system and these matches with unrestricted support in $[-1,1]^4$. The weighted marginal proves $m_4\ge m_2$. The conditional physical lower-bound argument requires the [analytic assumptions](README.md).

## A numerical search with every coordinate free

In each sector a point $p$ and direction $v$ give the column $(K_{ij}(p)vv^T)_{i\le j}$. For unit $v$ the columns form a compact set on the hyperplane where the constant matrix has trace one. A finite positive matrix measure is an integral of these generators, by taking a density with respect to its trace and decomposing each positive matrix spectrally. Compactness and conic Carathéodory give representations with at most 825 and 165 generators respectively. The two supports may be united by taking block sums and averaging over the plane symmetries. The locations and directions are unknown.

The [search](../solve38.py) tries [6,118 even and 2,265 odd generators](../search/support38.npz), allowing all nonnegative masses and all 46,052 earlier variables to change together. This yields 54,435 columns and 182,394 rows before presolve. The latter include 10,570 signed equations, one normalization, 170,833 comparisons and 990 new matches. Previous supporting rows follow from the matches and need no independent slack. The earlier witness is used for proposals and scaling only.

An invertible interpolation matrix on the 55 orbits of four distinct nodes improves sparsity. Independent numerical checks rebuild every column using the untransformed functions, and compare the 180 marginal entries with the two-face implementation. Dropping tiny entries and limiting the dictionary are discovery steps. A price on just this dictionary cannot prove a continuous lower bound. An upper bound on $m_4$ requires checking feasibility again with the exact coefficients.

## Exact tests on the continuous domain

The [113 saved directions](../data/squares38.zip) give linear inequalities on the same vertex masses. In each polynomial the two conjugate coefficients in each selected plane slot are equal. Thus each selected slot enters through $1$ and $X=\chi_3+\chi_{\bar 3}=6x$. Squaring a multilinear polynomial uses only $1,z,z^2$ in each such slot. The other slots carry $f$ or one of the [nonnegative Hermite remainders](delete35.md). Each remainder is a linear combination of the four measured functions. Consequently these integrals of nonnegative squares are linear combinations of the matched entries. The verifier rounds the projected coefficients upward, valid since vertex masses are nonnegative.

For the first direction take the polynomial with axial coefficients
$(a_j+b_j(X+Y)+c_jXY)/10000$ on one opposite pair, with $X,Y$ its two trace sums. The other pair carries the product of two lower interpolation remainders $w-P_{-1/2}$ with tangency at $x=-1/10$. The [verifier](../src/plane38.py) records the seven coefficient triples and independently evaluates this square in centered moments at tangency $z=-7/15$. Both upper evaluations agree within $10^{-12}$ on each witness.

| Two-face witness | Strict upper bound on first square | Excluded normalized vertex $\ell^1$ radius |
|---|---:|---:|
| Repaired trial | $-0.00031325402$ | $0.0013047163$ |
| Interpolated point | $-0.00031725277$ | $0.0013213712$ |

All 113 rows reject both points. For the first integer row $a$ and normalized witness $p$, any normalized $q$ with $a\cdot q\ge0$ obeys

$$
 \|q-p\|_1\ge\frac{-2a\cdot p}{\max a-\min a}.
$$

Indeed one can subtract the midpoint of the extreme coefficients since the mass difference sums to zero. The radius concerns distance in the 1,523 coordinates. Other points at the same objective value could survive these tests.

## Strict increase in the minimum

One way to bound $m_4$ uses the 113 plane inequalities and a fresh matrix price on the **weighted marginal**. The [price search](../price38.py) mixes three earlier linear budgets, releasing 33 vertex prices and all 113 new multipliers along with the 180 entries of the marginal price. Discovery uses a restricted set of prices. The resulting inequality applies to every feasible point of the full program with all earlier variables free.

After checking the marginal on 48 and 121 terminal rectangles up to exchange and repairing the other columns, the [first price](../data/early38.zip) gives

$$
 y_{\rm charge}\ge\frac{39710523598448610690880}{100000000000466792701927},
 \qquad m_4>0.50248482514342,\qquad
 m_4-m_2>0.00000004173577.
$$

The last inequality uses the [feasible two-face score](two37.md#measuring-the-change-in-the-minimum). This argument addresses alternative assignments with the same score, a question left open by excluding specific points. Both evaluations use 156,820 positive inequality multipliers including all 113 squares.

## Pricing the entire continuous four-face domain

A matrix price in one sector is a symmetric matrix
$Y(z,t,r,s)=\sum_{i\le j} K_{ij}(z,t,r,s)Y_{ij}$.
The integral of its trace pairing with $dN$ is nonnegative if $Y$ is positive semidefinite everywhere. To check this, bound **the entire curve** $h$ in each interval by a tetrahedron. The following enclosure uses the exact exponential.

For an interval $[a,b]$ and $\lambda=24/5$, set

$$
 R_v(x)=f(x)-f(v)[1+\lambda(x-v)+\lambda^2(x-v)^2/2].
$$

Use the four control vectors

$$
 h(a),\quad h(a)-\frac{R_b(a)}{R'_b(a)}h'(a),\quad
 h(b)-\frac{R_a(b)}{R'_a(b)}h'(b),\quad h(b).
$$

They are linearly independent. A linear functional vanishing on all four would give a quadratic plus a multiple of the exponential with a double zero at both endpoints. A nonzero exponential coefficient would contradict Rolle's theorem applied three times. A quadratic with these zeros vanishes identically.

The four coefficients of $h(x)$ in this basis sum to one by the constant coordinate. The first and last are $R_b(x)/R_b(a)$ and $R_a(x)/R_a(b)$, respectively. They are nonnegative by Taylor's theorem. The second coefficient vanishes at $a$ and has a double zero at $b$. Its derivative at $a$ is $-R'_b(a)/R_b(a)>0$. The third has the reversed endpoint conditions, with derivative $-R'_a(b)/R_a(b)<0$ at $b$. Neither has an interior zero by the same Rolle argument. Thus the curve lies in the convex hull, including at the endpoints.

The product in $Y$ is linear separately in the four input vectors. Taking three equal subintervals gives ten distinct controls including the shared endpoints. By convexity it suffices to check both price matrices on the 1,540 orbits of control tuples. The price has 825 independent entries in the even sector and 165 in the odd sector. The two sectors need no common eigenbasis. This is a sufficient test for a continuous price, and the control vectors themselves need not represent physical traces.

### Integer verification

The [verifier](../src/hull38.py) encloses every component of each control and each label coefficient by an integer center with error at most one at scale $P=10^{30}$. It uses the [rational exponential bounds](two37.md) at the four knots. If $L$ is the largest absolute center, each entry of $8P^4 K$ has absolute error at most $32(L+1)^3$, by telescoping the four factors in each of eight products. For a matrix, multiply this error by the sum of absolute prices in each row across all 55 terms. Subtract these row guards from the diagonal before checking positive definiteness with exact leading minors. Symmetric diagonal dominance covers every allowed perturbation.

For the projection to the original columns, first lift the price through the two axial congruences. Use the same product error estimate for the seven-label expansions, add the resulting upper errors and round each orbit average upward. A second calculation expands all 256 ordered terms and contracts one label at a time. Every coefficient must agree exactly. These computations use only integer and rational arithmetic.

The [numerical search](../net38.py) allows all 990 entries to change simultaneously with the 113 squares, the 33 earlier vertex prices, three previous supporting prices and the linear budget mixture. It uses the sum of log determinants over the control tuples and logarithmic barriers on the scalar constraints. The saved proposal, with a small diagonal addition to the constant coefficient, is checked independently. No convergence claim about that search is needed.

### Result using both joint price matrices

The [joint price](../data/net38.zip) has 156,823 positive inequality multipliers. The integer checks give

$$
 y_{\rm charge}\ge\frac{1240955937796997132133}{3124999999997221011635},
 \qquad \boxed{m_4>0.50248491653358},
 \qquad \boxed{m_4-m_2>0.00000013312593}.
$$

The strict improvement over the earlier **lower certificate** is 0.00000025675942 at the displayed precision. The smaller guaranteed change of the infima uses the two-face **upper endpoint**. The four-face certificate is one-sided. A physical lower bound at this level remains conditional on the [analytic derivation](README.md).

## Refinement to six intervals

Halving each interval replaces the ten control points with nineteen. The same convexity proof now uses $190\cdot191/2=18,145$ symmetry classes. This changes the sufficient test for a price. The underlying continuous problem defining $m_4$ is unchanged.

The [refined search](../net38.py) starts from the three-interval proposal, updates both sectors and all earlier free prices, and adds $2\cdot10^{-12}I$ to the two constant matrices before rounding. The [certificate](../data/fine38.zip) clears the control tests in both sectors. Both integer calculations give

$$
 y_{\rm charge}\ge\frac{39710617754705048487366}{100000000000506108808787},
 \qquad \boxed{m_4>0.50248495471409},
 \qquad \boxed{m_4-m_2>0.00000017130644}.
$$

The displayed lower bound improves on the two-face lower certificate by $0.00000029493993$. Relative to the gap between that certificate and $0.52776954201452$ this closes about $0.00116647\%$.

## Simultaneous readjustment

The [full numerical trial](../search/trial38.npz) fits the earlier system and the 8,383 atomic weights together in the [joint search](../solve38.py). The assembled matrix has 12,021,173 nonzero entries. After 132 iterations the solver reported an imprecise solution with unknown final status, no crossover basis and a relative objective gap of about $4.94\cdot10^{-7}$. The trial score was about $0.50248701648371$. There are 17 negative earlier entries and 167 violated comparisons in the normalized numerical model. All weights on the proposed support are positive. The largest numerical matching error is below $9.8\cdot10^{-14}$, and the vertex vector moved by about $0.07415$ in $\ell^1$ from the tighter two-face witness. None of these numerical diagnostics establishes a bound.

### From the full trial to a continuous lower bound

Discard all 990 numerical matching prices. Add the linear part of this trial to the three earlier budgets and let their mixing ratios change. The [search](../net38.py) also adjusts 36 earlier vertex prices, the 113 new square prices, three older supporting prices and all 990 coefficients of the two matrix sectors. The [initial proposal](../search/start38.npz) uses three subintervals. The [final proposal](../search/full38.npz) uses six. Both sectors of the final price must pass at all 18,145 control tuples after a constant diagonal addition of $3\cdot10^{-12}$ and rounding. Zero prices preserve the positions of the three earlier four-face certificates.

The [full certificate](../data/full38.zip) uses 156,827 positive comparison multipliers. Two integer evaluations give

$$
 y_{\rm charge}\ge\frac{2481928024577673724866}{6250000000040760878267},
 \qquad \boxed{m_4>0.50248527210125},
 \qquad \boxed{m_4-m_2>0.00000048869360}.
$$

The lower certificate rises by 0.00000061232709 at the displayed precision, closing about 0.002422% of the earlier gap to the benchmark. The strict bound on $m_4-m_2$ uses the earlier feasible point. The physical lower-bound interpretation remains conditional on the [analytic derivation](README.md).

## Measuring the increase after readjustment

The [exact feasible point](../data/point38.zip) gives the other side of the comparison. Together with the full price it proves

$$
 \boxed{0.50248527210125<m_4<0.50248701648371}.
$$

Subtract the [two-face endpoints](two37.md#measuring-the-change-in-the-minimum) in reverse order to obtain

$$
 \boxed{0.00000048869360<m_4-m_2<0.00000235670955}.
$$

The first interval has width 0.00000174438246. Neither upper endpoint in the comparison gives a physical upper bound. A single representing measure supplies every higher mixed moment for this witness. Consequently a lower bound beyond its score must use information beyond positivity and the existing matches.

### One rational point for the whole linear system

The [restoration](../restore38.py) starts with the dyadic values of the earlier coordinates in the full trial. After elimination it searches for a small correction in the remaining free coordinates. It uses all signed relations, variable bounds, the normalization and the previously identified tight relations. In a successful search the number of additional comparisons rose from 1,383 to 3,001 in 20 passes. One comparison still failed after exact substitution. A small linear program adjusted 14 free coordinates, preserving the tight equations. The [saved correction](../search/correction38.npz) includes this last change.

The [verifier](../src/upper38.py) works directly on the resulting integers. After normalization every coordinate is positive and differs from the full trial by less than $7\cdot10^{-12}$. All 10,570 signed equations hold exactly. Among the original 170,833 comparisons, 460 are tight. All 123 subsequent price and square comparisons are strict. The charge is

$$
 y_{\rm charge}=
 \frac{12290304609827807432233557299911141963451}
      {30948500982134506872478105600000000000000}.
$$

### Certifying all 990 measured entries

The construction uses an eight-point uniform grid on $[-1,1]$. The pair symmetries leave 36 types of opposite pair, hence 666 types of quadruple. Splitting a mass uniformly over the ordered tuples in its orbit realizes each ordered moment. In each axial block we supply 611 positive definite rational matrices at the same 611 orbits. The other 55 matrices are determined by the measurements. All exponentials in this argument have their true values.

Select the four grid indices $0,2,4,7$ counting from zero. Form $V$ with rows $h$ at those knots. For any row of function values or label coefficients $w$, use the cardinal coordinates $wV^{-1}$. The replay proves $\det V>0$. This change of basis in each slot commutes with the symmetrization and is invertible on the invariant products. At a knot the new row is a coordinate vector. The 55 orbits made entirely of knots therefore give a diagonal evaluation matrix, with diagonal entries $1/d_i$ where $d_i$ is the number of distinct ordered tuples in that orbit.

In a fixed sector let $B_i$ be the corresponding measured cardinal matrix and $K_i$ the cardinal product. After subtracting the supplied masses $A_p$ put

$$
 R_i=B_i-\sum_{p\ \mathrm{supplied}}K_i(p)A_p.
$$

Assign the matrix $d_iR_i$ to the matching knot orbit. This solves the equations exactly if every $R_i$ is positive semidefinite. The verifier proves **strict** positive definiteness. The 55 residuals are computed separately in each sector but use the same original point, the same trace locations and the same permutation averaging. Taking their block sum and undoing the axial congruence yields one measure.

### Directed bounds for the residuals

The supplied matrices are integers divided by $10^{30}$. The numerical search undoes the trial column scaling, groups the rank-one masses and fits a small correction in each matrix's Cholesky coordinates. Only the final integers enter the proof.

Each component for Cramer's rule has an integer center within one unit at scale $10^{34}$. A four-by-four determinant at that scale has absolute error at most $96(L+1)^3$ when the largest absolute center is $L$. This follows from 24 signed products with four factors each. Bounding the ratios at both endpoints of the numerator and the positive denominator yields new centers within one unit at scale $10^{25}$. The eight-term product rule from the lower proof now bounds the cardinal products for both the ordered label data and the grid.

For the targets, multiply the product error by the nonnegative ordered masses and apply the absolute axial change of basis. For the supplied part, multiply by the entrywise absolute matrix masses. Sum both errors, then subtract each row sum of this error matrix from the corresponding diagonal of the nominal residual. The same diagonal-dominance argument bounds the exact residual from below. Integer leading minors are positive for every guarded matrix and for every supplied matrix. All 666 orbit masses in both sectors therefore exist simultaneously. The verifier also rejects the earlier two-face point with these proposed masses.

### Consequence for further moment tests

Even an everywhere positive definite continuous matrix density can realize these measurements. Replace the 666 point orbits by small continuous probability bumps symmetrized over the plane permutations, with one-sided support where necessary. The 55 knot columns converge to the invertible diagonal matrix above. Subtract the moments of a sufficiently small positive constant identity density in each sector, keep the 611 supplied matrices fixed, and solve for the other 55 matrices using the perturbed columns. Continuity and the strict margins keep them positive definite. Adding back the constant density proves the assertion.

Thus further positivity tests on the same four trace variables and axial vector, without additional measured data or relations, still admit this point. The construction does not supply a compatible Wilson configuration on neighboring links.

One [square involving the imaginary part of a trace](phase38.md) already excludes this witness. It couples the two axial sectors through data that the real-trace projection drops. The effect of adding this test to the optimization is open.
