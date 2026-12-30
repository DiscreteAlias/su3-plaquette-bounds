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
