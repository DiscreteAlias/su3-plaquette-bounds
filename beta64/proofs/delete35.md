# Swapping reflected halves with a reweighted boundary

The [block argument](../../pressure/local_moments.md) compares two configurations through their interface. For two reflected halves of the same periodic lattice the interior weights match exactly. One can exchange the halves conditional on the interface, leaving only a few boundary face factors to price. The resulting tests follow from conditional independence and site reflection. They require neither the large moment program nor a truncation of the Wilson action.

## The conditional square

Use the [outgoing convention](layer19.md) for the six faces around a time-directed link. Choose the site reflection perpendicular to one spatial axis through this link. The two incident faces exchanged by reflection will be denoted by $U_+$ and $U_-$, oriented to start along the same time link. The four remaining incident faces $V_1,\ldots,V_4$ lie in the fixed plane, in two opposite pairs.

Fix all links lying in this plane and the antipodal plane. Conditional on these links the remaining variables split into two independent reflected copies. Indeed each plaquette is either entirely on the fixed planes or belongs to one half, possibly using fixed links. The product Haar reference measure factorizes and the Wilson factors of the two halves are exchanged by reflection. This applies also to side four. Thus for every bounded function $F$ on the positive half and fixed planes, and every nonnegative bounded plane factor $G$,

$$
 \mathbb E_\mu [G F\,\overline{F\circ\theta}]
   =\mathbb E_\mu[G\,|\mathbb E_\mu(F\mid\text{fixed planes})|^2]\ge0 .
$$

Here $\theta$ is reflection and conjugation is written explicitly. In particular we need positivity of $G$ at physical group elements. Its expansion coefficients can have either sign.

Use the normalized weight $w(x)=e^{b x}/c$ at $b=32/5$, $x=h(V)=\operatorname{Re}\operatorname{Tr}V/3$, and $c$ its single-face Haar normalization. Set $q_j=\alpha_j\chi_j/w$ for $j=0,\ldots,5$ and $q_6=1-\sum_{j<6}q_j$. The expectation of the product of these six outgoing labels is the ordered vertex mass. On the reflected axial slot use $q_{\bar j}$, since reflection preserves the outgoing orientation but the formula conjugates the second factor.

Assign one of four types to each plane face.

| Type | Factor in $G$ | Additional index in $F$ |
|---|---|---|
| I | $1$ | none |
| V | $1/w$ | none |
| T | $1/w$ | $f_a$ in $(1,\chi_3,\chi_{\bar3})$ |
| D | $R(x)/w$ | none |

Take $F$ to be the sum of $v_{j,\mathbf a}q_j(U_+)\prod_{k\in T}f_{a_k}(V_k)$ with real integer coefficients. The T factors after multiplication are exactly $f_a\bar f_{a'}/w$, whose character products use only the six resolved labels. V gives $q_0$. I gives the sum of all seven $q_j$.

## Three choices of boundary residual

For $u$ in $(-1/2,1)$ put $P_0(x)=w(u)[1+b(x-u)]$. For $s=-1/2$ or $s=1$ use

$$
 P_s(x)=P_0(x)+\frac{w(s)-P_0(s)}{(s-u)^2}(x-u)^2.
$$

Here the notation $P_0$ designates the tangent only. Use $R=w-P_0$, $w-P_{-1/2}$ or $P_1-w$. Convexity gives the first sign. For the other two, the error of quadratic interpolation at the double node $u$ and the simple node $s$ is $w'''(\xi)(x-u)^2(x-s)/6$. This follows by subtracting a multiple of that cubic to create an additional zero at $x$ and applying Rolle's theorem three times. At a node the error vanishes. Since $w'''>0$ and $-1/2\le x\le1$, all three residuals are nonnegative.

If $P=\sum_{j<6}p_j\chi_j$ is any of these three polynomials, then

$$
 \frac{w-P}{w}=\sum_{j<6}(1-p_j/\alpha_j)q_j+q_6 .
$$

Reverse every sign for the right endpoint. With character order $(1,3,\bar3,6,\bar6,8)$ the expansions of $6h$ and $36h^2$ have vectors $(0,1,1,0,0,0)$ and $(2,1,1,1,1,2)$ respectively. Multiple D positions use the same residual. They are different physical faces, so products are evaluated on the common six-slot law, including the pooled high labels.

## Exact rows

The [generator](../src/delete35.py) receives the four-character layout, the anchor code $-1,0,1$, a numerator for $u$ over 20 and an integer vector of length $7\cdot3^{\#T}$. The codes select the left endpoint, tangent and right endpoint respectively. Each exponential is enclosed by the degree-50 Taylor sum with absolute tail at $z=|bx|$ bounded by $z^{51}/(51!(1-z/52))$. The checker applies rational intervals for the normalization and every character coefficient. It contracts the two integer vectors with the T products and other selector tensors, then groups by vertex orbit and the multisets of T and D coefficient classes. The orbit map already conjugates the negative axial slot. The sum of absolute integer contributions in a group is bounded by $7^6 3^4 10000^2<2^{63}$.

The products of coefficient intervals are rounded outward at scale $10^{22}$. Multiply each grouped integer by the upper endpoint if positive and by the lower endpoint otherwise. Finally divide by the vertex orbit size to pass from the ordered probability to the orbit mass. Round each coefficient upward after scaling by $10^{12}/\max|v|^2$. Nonnegative orbit masses make both enlargements valid.

The 128 directions were chosen by numerical eigentests of the boundary matrices followed by selection for violation and linear independence. The numerical search does not enter the proof. The inequalities are necessary conditions for the physical measure.
