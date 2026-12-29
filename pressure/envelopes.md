# A uniform test over all even volumes

Use the definitions and transfer argument in [the two-geometry comparison](pointwise.md). The results here include the smaller boxes explicitly. They concern the four-dimensional SU(3) Wilson model with periodic boundaries and the pressure per plaquette. The only numerics needed for the volume error are single-group integrals.

## The pressure increment

Put $b=32/5$, $D_L=p_L(b)-p_L(6)$, and $D_*=\inf_{L\ge4,\ L\text{ even}}D_L$. For even $n\ge4$ define

$$
D_n^+=\min_{4\le L\le n,\ L\text{ even}}D_L,\qquad
D_n^-=\min\{D_n^+,D_n-E_n(b)\}.
$$

In addition to the choices in (1) of the comparison, one may minimize $E_n$ with the tree bound below. Then

$$
D_n^-\le D_*\le D_n^+,\qquad D_n^+-D_n^- < \frac{3.87490}{n}.
\tag{5}
$$

Indeed $p_L(b)\ge p_n(b)-E_n(b)$ and $p_L(6)\le p_n(6)$ for $L\ge n$. This proves (5) once $E_n(b)<3.87490/n$ is established. There is no second volume charge from coupling six. The same argument works with any nonnegative starting coupling.

Thus if $D_*\ge0.211108+\eta$ for some $\eta>0$, the test $D_n^->0.211108$ must succeed at every even $n>3.87490/\eta$ with exact pressures. If $D_*<0.211108$, a finite box violates the proposed bound. Equality needs separate treatment. This supplies a finite test in principle for either strict outcome. The number of variables in the finite integrals grows very quickly. No value of $D_*$ is inferred here.

## The pointwise plaquette

At any $b>0$, let $A(b)=\inf_L u_L(b)$ and $C(b)=\sup_L u_L(b)$ over the same even sides. Denote the endpoints of (3) by $a_{n,r},c_{n,r}$, with $0<r<b$. Include smaller boxes by forming

$$
a^*_{n,r}=\min\big(\{a_{n,r}\}\cup\{u_L(b):4\le L<n,\ L\text{ even}\}\big),
$$

and define $c^*_{n,r}$ by the corresponding maximum with $c_{n,r}$. Then

$$
\begin{aligned}
A(b-r)-E_n(b)/r &\le a^*_{n,r}\le A(b-)\le A(b),\\
C(b)&\le C(b+)\le c^*_{n,r}\le C(b+r)+E_n(b)/r.
\end{aligned}
\tag{6}
$$

For the outside inequalities use convexity on the box of side $n$ itself. Its backward secant is at least $u_n(b-r)$, and its forward secant is at most $u_n(b+r)$. Each smaller box has increasing plaquette. For the inside inequalities, (3) and the explicit smaller boxes bound every volume. At fixed $n,r$ the endpoints are continuous in $b$ since the finite pressures and the error formulas are continuous. Apply the bounds at neighboring couplings and take the one-sided limits.

As $r\downarrow0$ with $nr\to\infty$, (6) converges to the exact lower and upper envelopes under arbitrarily small coupling perturbations. For example, if $u_L(b-r)\ge c+\eta$ at every allowed volume, the lower test must exceed $c$ as soon as $E_n(b)<r\eta$. Conversely a strict pass at finite $n,r$ implies a strict bound throughout some neighborhood, by continuity of the test. The error $E_n(b)/r$ costs less than $3.87490/(nr)$ at $b=6.4$. This result does not assume a smooth response to the coupling. A jump could make $A(b-)$ smaller than $A(b)$ or $C(b+)$ larger than $C(b)$.

## The tree bound

For $c(b)=\int \exp(bh)\,dU$, set $H_z(b)=z^{-1}\log c(zb)$ for $z>0$ and $z_n=3n^3/(n^3-1)$. Use

$$
E_n^{\rm tree}(b)=\frac{H_{z_n}(b)+3H_3(b)-4\log c(b)}{2n}.
$$

To justify this option in (1), work first with the polynomial weights of the transfer proof. The transverse periodic graph has $V$ sites, $3V$ undirected edges including any parallel copies, and degree six. There is a random spanning tree in which each edge has inclusion probability $\theta=(V-1)/(3V)$.

Here is an elementary proof of that assertion. Every nonempty proper set of vertices has at least six crossing edges. In each direction where some coordinate line is mixed, it has at least two. If there are $j$ such directions, membership is constant along every other direction, so each mixed line repeats at least $2^{3-j}$ times. Hence the cut has at least $2j\,2^{3-j}\ge6$ edges. In particular a proper cluster of $v$ vertices contains at most $3(v-1)$ internal edges. For any subset $F$ of edges with $k$ connected components including isolated vertices, $\theta |F|\le V-k$. For $k=1$ use the total number of edges. For $k>1$ sum the internal-edge bound.

Given any real edge prices, greedily accept edges in decreasing order unless they close a cycle. At every prefix the accepted forest has $V-k$ edges, since it connects each component of the prefix. This dominates the sum of the constant vector $\theta$ over the prefix, with equality at the end. Summing by parts proves that the final tree earns at least the price of that constant vector. Hence the vector is in the convex hull of spanning tree indicators by finite-dimensional separation. Take the corresponding probability law.

At fixed spatial links $U$ the diagonal of $KP$ in the transfer proof is the integral over site gauges $g$ of

$$
\prod_e f_e(g),\qquad f_e(g)=w(U_e g_y U_e^* g_x^*)\quad(e=xy).
$$

This product is the weighted geometric mean over trees $T$ of $\prod_{e\in T} f_e^{1/\theta}$. By Hölder its integral is bounded above by the weighted geometric mean of the tree integrals. Each tree integral equals $(\int w^{1/\theta})^{V-1}$ by integrating one leaf after another. Use this estimate in place of $(\max w)^{3V}$ in the trace bound. The same lower bound on the largest eigenvalue applies. Pass to Wilson weights by uniform approximation as before. In one direction the pressure loss from length $n$ to any $s\ge n$ is at most

$$
\frac{H_{3V/(V-1)}(b)-\log c(b)}{2n}.
$$

Lengthen the four sides from $n$ to $s$ successively. The transverse volumes are $n^3,sn^2,s^2n,s^3$. Now let $s$ tend to infinity. The last three exponents tend to 3 and the first remains $z_n$. This proves the claimed error bound against the infinite-volume pressure. Monotonicity then gives it for every $L\ge n$.

## Exact constants and finite arithmetic

Run `python3 -I -B -S check_envelopes.py`. Since Haar measure has mass one, $H_z(b)$ increases with $z$ by the power mean inequality. At $b=32/5$ the [checker](check_envelopes.py) proves $\log c(b)>1.41000$, $H_3(b)<3.34058$ and $H_{64/21}(b)<3.36806$. Thus for $n\ge4$,

$$
n E_n^{\rm tree}(b) < (3.36806+3\cdot3.34058-4\cdot1.41000)/2=3.87490.
$$

For the Haar integrals, $6h$ is the sum of the fundamental and conjugate characters. Tensoring a label $(i,j)$ with the fundamental gives shifts $(1,0),(-1,1),(0,-1)$, dropping labels with a negative coordinate. These come from adding a box to one row of $(i+j,j,0)$ and removing a full three-box column if needed. The conjugate gives the coordinate-swapped shifts. At order $k$ the trivial multiplicity divided by $6^k$ is the Haar moment, between zero and one. The checker also verifies the total dimension $6^k$. The exponential Taylor sum through order 80 is a lower bound and the remainder is at most $x^{81}/(81!(1-x/82))$ at each argument $0\le x<82$ used here.

For finite-pressure or finite-plaquette inputs at arbitrary rational nonnegative couplings one can obtain rational enclosures of arbitrarily small error. For example set $T_d(x)=\sum_{j=0}^d x^j/j!$ and use the strictly positive polynomial $T_d(b(h+1/2))/T_d(b/2)$. On $[0,X]$ with $X=3b/2<d+2$, the ratio $e^x/T_d(x)$ is increasing and lies in $[1,1+\sigma]$ with

$$
\sigma=\frac{X^{d+1}}{(d+1)!(1-X/(d+2))T_d(X)}.
$$

Thus the error in log weight is at most $\log(1+\sigma)$, also bounding the pressure error. The same covariance estimate as in the comparison bounds the fixed-volume plaquette error by $3(6L^4)\log(1+\sigma)/4$. The polynomial integrals are rational as explained there. Logarithms of positive rationals can be enclosed via the series for $2\operatorname{atanh}((x-1)/(x+1))$ and a geometric tail. Certified errors must be charged with their corresponding signs in the tests.

## A pressure test with rational moment certificates only

One can replace every finite pressure in the increment test by the extrema of [periodic moment programs](moments.md). This yields a finite search for strict bounds without evaluating partition functions or assuming differentiability of the limiting pressure. The resulting programs can still be prohibitively large.

For every even $4\le L\le n$ divide $[6,6.4]$ into $K=8n$ equal subintervals. At each grid point choose the sufficient degree for error $1/(16n)$ in the periodic moment calculation. The same degree computed at $L=n,b=6.4$ suffices throughout by monotonicity of the requirements in $\gamma$ and $(2M+1)C$. This degree is $O(n^3)$. Take a certified lower bound on the minimum and an upper bound on the maximum each within $1/(40n)$ of its respective optimum. Strict rational certificates exist by the [separation argument](local_moments.md).

Use the lower values at left endpoints and the upper values at right endpoints, with the common factor $0.4/K$, to form $d_L^-,d_L^+$. They enclose $D_L$ since $u_L$ is increasing. The true Riemann gap telescopes to at most $0.4/K$ by $0\le u_L\le1$. For the certificates with the separate errors above, the width is at most

$$
 0.4/K+0.8\left(1/(16n)+1/(40n)\right)=0.12/n .
$$

To implement the search, enumerate all the rational certificates together and stop when the resulting Riemann width is below $0.12/n$ at each volume. This joint test uses only rational comparisons, and certificates with strictly smaller errors ensure termination.

Use the minimum of the upper sums as the overall upper endpoint and the minimum of the lower sums and $d_n^- -3.87490/n$ as the lower endpoint. By (5) they bracket $D_*$ with width below $3.99490/n$. Thus **a uniform margin $\eta>0$ above a pressure threshold guarantees a finite rational proof for any even $n>4/\eta$**. One can use 0.211108 as the threshold or [0.208496371 for the plaquette consequence](color_curvature.md). The existence of either margin is unknown.
