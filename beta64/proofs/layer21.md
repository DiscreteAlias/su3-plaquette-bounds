# One signed law and its two reflections

## Common law and the two reflecting planes

Write the cyclic square as $(e,a,c,b)$ directed along $+x,+y,-x,-y$. Table entries below use argument order $(e,c,a,b)$. For the parallel exterior triple at $e$ use transverse coordinates $(0,1),(-1,0),(0,-1)$ and direction $-x$. At $c$ use $(1,1),(2,0),(1,-1)$ and direction $+x$. The order is bent, straight, bent. The triples are disjoint also at side four. If both triples are stored in the same global direction, the second signed histogram has to be dualized.

The four classes are $0,+,-,H$, where $H$ contains every label of degree at least two. The seven classes resolve $H$ into $6,\bar6,8$ and the remaining tail. The exterior histograms $g,h$ count the four classes on the respective triples. The positional masks $u,v$ specify which of their three positions are occupied. Consequently $k=g_0=3-|u|$ and $l=h_0=3-|v|$.

| Table | Square labels | Exterior information | New variables | Mark tests | Leg tests |
|---|---|---|---:|---:|---:|
| $X$ | Four classes | $k,l$ | 760 | 7 of order 16 | 88 of order 4 |
| $Y$ | Seven classes | $k,l$ | 6,028 | 18 of order 28 | 246 of order 7 |
| $J$ | Four classes | $g,h$ | 16,424 | 7 of order 80 | 1,676 of order 4 |
| $R$ | Four classes | $u,v$ | 1,872 | 7 of order 32 | 216 of order 4 |

Each of $Y,J,R$ projects to $X$. The other projections recover the previous one-sided square, bridge, signed neighborhood, shared positions and both four-wing marginals. The symmetry reduction uses leg exchange, simultaneous exchange of marks and exteriors, global charge conjugation and simultaneous reversal of both masks. It never conjugates one half independently. The tables describe ordered masses, so the projection sums retain multiplicities even if symmetry identifies columns.

**Existence of one coupling.** Draw $X$, then draw each refinement from its conditional distribution over that atom. Assign the histogram's nonzero labels uniformly to the occupied exterior slots on each side. Their counts agree. On each side draw the six other leg bits from the four-wing law conditional on the mark class, the three common wing bits and the other three opposite bits. Use the reversed frame at the other mark. Zero-mass conditioning events require no choice. This constructs a law on the 22 links at the stated resolutions. Conditional independence serves only to exhibit a coupling. The physical law is free to have other dependencies. The resulting marginals require neither a global lattice extension nor positivity of every matrix on a joint refinement of all four tables.

For any table $P$ with exterior indices $s,r$ use the two matrices
$$
 G^{a b}_{(e,s),(c,r)}=P(e,c,a,b,s,r),\qquad
 B^{e c s r}_{a,b}=P(e,c,a,b,s,r).
$$
For $G$, the plane $y=1/2$ exchanges the marks and their exteriors, and $a,b$ are fixed crossing labels. For $B$, the plane $x=1/2$ has all eight parallel links crossing it and exchanges the legs. Include the opposite plane on the torus in each case. After fixing the disjoint crossing links, a prescribed crossing character gives a positive kernel by its representation-entry expansion. Summing the allowed assignments preserves positivity. Off-plane projected factors are paired by reflection and complex conjugation. The local cyclic directions cancel the dualization. The two PSD implications are separate. If $s\ne r$, the corresponding off-diagonal part of $G$ need not be PSD by itself.

We check all 305 old matrices, including the 116 leg representatives, and the 2,265 in the table. There are 2,570 indexed reflection tests plus the nine pair, 21 axial and three staple matrices. The first set includes weakened diagonals of the older type. If $D$ is a symmetric nonnegative matrix of joint self-pair events, replacing it by $\operatorname{diag}(D\mathbf 1)$ increases a quadratic form by $\frac12\sum_{ij}D_{ij}(f_i-f_j)^2$. This explains why passing a one-sided test is insufficient for its joint counterpart.

## Tests at fixed exteriors

All conditions below are unnormalized joint masses with the same exterior event on both sides of each inequality. Only parallel spectator labels are fixed. They are unchanged by insertion on the central square. At the bond cut through these links, the corresponding projected crossing kernels are positive. Summing their allowed assignments proves the same comparisons for count, positional and histogram events.

**Vacant and occupied marks.** The 2,544 repriced conditional rows use the four-channel proof in the inherited sources. From four vacancies the per-sign fundamental coefficient is $9t^6$. For the seven-label table and a self-conjugate count condition, the sextet and adjoint comparisons use $d_i^2\lambda_i^6$, where $\lambda_i$ is the character eigenvalue of the normalized one-face weight. For the sextet, conjugation relates the two signs under the count condition. We never deduce that same sign symmetry at a fixed non-self-conjugate histogram.

For a sign $i$ let $j$ be its dual, $m=\lambda_6$, $n=\lambda_8$, $S=P(i,0,0,0)$, $T=P(j,i,i,i)$, $Z=P(0,j,j,j)$ and $D=P(H,i,i,i)+P(H,j,j,j)$. The two high outputs have disjoint signed targets. The inequalities, before outward rounding, are
$$
 T+kD+bZ\ \ge\ [3t^5+kt^4(6m+8n)+bt^4]\,S,
 \qquad k\in\{1,3\},\quad b\in\{0,3/2\},
$$
$$
 \frac{1+z}{3t^3}T+
 \frac{(1+1/z)(6/m+8/n)}{3600t^2}D
 \ \ge\ (37t/30)^2 S,\qquad z=1/3.
$$
Use both choices of input mark and both signs. The Casimir estimates are replayed by `star19.validate`, with the two checked finite margins above $0.0031327$ and $0.0780973$. Their interpretation uses the inherited projected color calculation.

**Simultaneous allocations.** Fix one of the 16 ordered pairs of counts in $Y$, 64 pairs of positional masks in $R$, or 400 pairs of signed histograms in $J$. In each case take exact sources $s=(i,j)$, vacant legs and a directed fundamental insertion. Use $i,j$ in the six resolved classes of $Y$ or the three resolved classes of $R,J$. Let $p_s=P(i,j,0,0)$ and let $P_Q$ be the mass with both legs positive fundamental and ordered outputs of the two marks in bin $Q$. Set
$$
 w_{iI}=\frac{d_I\lambda_i}{3d_i\lambda_I},\qquad
 W_{sQ}=\sum_{\substack{I\subset3\otimes i,\ K\subset3\otimes j\$I,K)\in Q}} w_{iI}w_{jK}.
$$

The directed reflection comparison gives a pairing at least $3t p_s$. Integrating the two vacant links gives a factor $1/3$ each. Summing projected color indices at each occupied link gives $d_I/d_i$ by tracing the intertwiner. Thus the squared norm on a fine output is $p_s w_{iI}w_{jK}/t^2$. For fixed fine output the sum intertwines both translation actions on each link, so distinct exact sources are orthogonal. Bessel on a common output and Cauchy–Schwarz within each bin give
$$
 a_{sQ}\ge0,\qquad
 \sum_s a_{sQ}\le P_Q,\qquad
 \sum_Q\sqrt{W_{sQ}a_{sQ}}\ge3t^2\sqrt{p_s}.
$$
The same probabilities appear throughout. Capacities are simultaneous within each exterior event and resolution. There is no imposed cross-resolution equality of auxiliary allocations and no assumption that different input geometries are mutually orthogonal.

For strictly positive output prices $c_Q$, the minimum cost of one source is $9t^4p_s/\sum_Q(W_{sQ}/c_Q)$ by weighted Cauchy–Schwarz. It is attained by allocating in proportion to $W_{sQ}/c_Q^2$. Summing those minima must cost at most $\sum_Q c_QP_Q$. All positive prices suffice by closed convex separation as proved in `prior/SU3-Joint-64.md`. In the lower calculation each selected price gives a necessary linear inequality. In the upper calculation explicit allocations prove feasibility for the whole family.

## Reversing which pair is vacant

Keep the same $x$ reflection and both exterior events. Put $e=c=0$ and fix $a=b=i$. Equal **cyclic** leg labels give a reflected pair of half-events, which preserves the directed comparison. We do not rotate the prescribed spectator events or assume a separate inequality for unequal leg labels. The central insertions now send the two marks to $+,+$. The two vacant-mark Haar contractions and the two projected leg norms give
$$
 3t^2\sqrt{P(0,0,i,i)}
 \ \le\ \sum_{A,B}\sqrt{W_{ii,(A,B)} P(+,+,A,B)}.
$$
The ordered bin notation uses the same weights as before. Orthogonality of distinct matching input labels within one such group follows by tracing the leg intertwiners with the two vacant marks integrated. This gives additional simultaneous positive-price tests among the matched inputs. We assign them a separate set of capacities from the mark-input test.
