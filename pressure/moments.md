# Pointwise convergence by swapping two lattices

This argument concerns a **complete** moment program with Schwinger–Dyson equations. Its constraints differ from the selected inequalities in the numerical certificate at 6.4. The degree bounds here are sufficient and the full programs are very large.

On the periodic lattice of side $L\ge4$ write $h(M)=\operatorname{Re}\operatorname{Tr}M/3$, $V=b\sum_p h(U_p)$ with $b>0$, and $H=h(U_{p_0})$ for a chosen plaquette. Let $u_L(b)$ denote its true expectation under the weight $e^V$.

**Result.** Both extrema of the moment program below are within $\varepsilon$ of $u_L(b)$ for total degree

$$
 D=O\big(bL^3+\log(1+bL^4)+\log(1/\varepsilon)+1\big),\qquad 0<\varepsilon<1 .
$$

The key is to couple a proposed moment table to a true Gibbs sample and exchange the links in a particular order. A fully exchanged plaquette has exactly its initial *combined* energy in the two copies. The error depends on a moving surface. A [local version](local_moments.md) treats unbounded volumes at a single coupling.

## The finite program

Use real polynomials in the real and imaginary parts of all link entries, restricted to the product of copies of $\mathrm{SU}(3)$. Degree means ordinary total degree before restriction. In particular adjoints are linear. For an even integer $m\ge2$ put $D=4m+24$. Extremize $\Lambda(H)$ over every real linear functional on the degree-$D$ space such that

1. $\Lambda(1)=1$ and $\Lambda(q^2)\ge0$ for $\deg q\le D/2$.
2. For every infinitesimal left translation $D_A$ and every polynomial $f$ of degree at most $D-4$,
$$
 \Lambda(D_A f+fD_A V)=0.
$$

The second condition is the Schwinger–Dyson equation. A basis in the Lie algebra and the monomials suffice. Take the entire polynomial quotient at this degree. One way to implement it is to impose that the moment vector vanishes on the kernel of the degree-$D$ monomial Gram matrix under product Haar measure. Haar measure has full support, so vanishing in that Gram matrix is equivalent to identically zero on the group. The matrix uses degrees through $2D$, as known data only. Its entries are rational by the [Haar projection argument](pointwise.md). Thus at rational coupling the program has a finite rational description. The Gibbs expectation itself satisfies all constraints by Haar invariance.

For every real link coordinate $x$, the other coordinates in the same complex column give a sum of squares for $1-x^2$. A telescoping sum shows that one minus any squared monomial through degree $D$ is a sum of squares at that degree. Split a monomial into two of degree at most $D/2$ and apply Cauchy–Schwarz. Every moment is bounded in absolute value by one, so the feasible set is compact.

## The swap and its cut

Let $X$ denote the unknowns of the moment program and $Y$ an independent lattice with genuine Gibbs law $\mu_b$. Write $\Phi=\Lambda\otimes\mu_b$. It is positive on squares through degree $D$ by first fixing $Y$. Identities on the two groups are valid for the same reason. Integration by parts holds in either copy, and hence for a sum of generators. No representing measure for $\Lambda$ is assumed.

Order the $M=4L^4$ positive links as follows. For dimension $d$ sweep the slices $k=0,\ldots,L-1$ normal to the first remaining axis. In each slice first process all transverse links by the rule in dimension $d-1$. Then process all outgoing normal links of that slice in any order. In dimension one there are just the normal links.

For a prefix $S$ write $P_S$ for the operation of swapping the two copies on $S$. Let $e$ be the next link. Call a plaquette affected if it has links on both sides of the cut or contains $e$. The maximum count satisfies

$$
 F_1=0,\qquad F_d\le F_{d-1}+2(d-1)L^{d-1}+1,\qquad
 F_4\le C_L=6L^3+4L^2+2L+3 .
$$

Indeed purely transverse faces contribute at most $F_{d-1}$ in the current slice, and zero during the normal step. For faces containing the normal axis, pair transverse links in successive slices at each of the $(d-1)L^{d-1}$ transverse positions. There is at most one affected wrap face per position. During transverse processing in an interior slice the incoming normal links are all swapped, the outgoing ones all unswapped. At most one of the two adjacent faces is affected per position, except at the active transverse link where both may be. During normal processing only the outgoing interface and wrap can contribute. At either end slice the wrap coincides with one of the adjacent interfaces.

Write $\mathcal V(X,Y)=V(X)+V(Y)$ and $Z=(X,Y)$. Let $Z_s$ be obtained from $Z$ by left multiplication of the two original $e$-links by $e^{sA_X},e^{sA_Y}$, $0\le s\le1$, for fixed traceless skew-Hermitian generators of operator norm at most 5. Every pair of endpoint translations in $\mathrm{SU}(3)$ is available. If the three principal eigenphases sum to $\pm2\pi$, shift the phase largest in that sign by $\mp2\pi$. The operator norm of the resulting logarithm is at most $4\pi/3<5$.

Use either $P=P_S$ or $P_{S\cup\{e\}}$ and put

$$
 B_s=\mathcal V(P Z_s)-\mathcal V(Z),\qquad
 \gamma=3b C_L,\qquad C=60b.
$$

Each affected face contributes between $-3b$ and $3b$ to $B_s$ since $-1/2\le h\le1$. The remaining terms cancel. The derivative $D_A\mathcal V(Z)$, using the two logarithms as generator, differentiates only twelve terms. Each is a normalized real trace of a four-link word with one constant contraction inserted, scaled by at most $5b$. Thus the sum of the absolute scales is bounded by $C$.

## Why these bounds hold on moment tables

If $M$ is a word of at most four link matrices or adjoints interspersed with constant unitaries and possibly a constant contraction, then $1\pm h(M)$ are sums of squares through degree eight. Indeed $1\pm h(M)$ is
$$
\frac{1}{6}\left(\|I\pm M\|_F^2+3-\|M\|_F^2\right),
$$
and the last difference is a nonnegative constant. This also works with constant unitaries of determinant different from one. For a word in $\mathrm{SU}(3)$ write $x+iy=\operatorname{Tr}M/3$. The lower endpoint has a sharper formula
$$
 6(x+1/2)=4(x+1/2)^2+(1-x^2-y^2)+(1+2x-3x^2+y^2).
$$
The last two summands are $\|M-(x+iy)I\|_F^2/3$ and $2\|(M-M^*)/(2i)-yI\|_F^2/3$. The latter uses $\operatorname{Tr}M^2=(\operatorname{Tr}M)^2-2\overline{\operatorname{Tr}M}$. These are polynomial identities in the quotient.

Thus $\gamma\pm B_s$ are sums of squares through degree eight, by adding the endpoint bounds with nonnegative coefficients.

Any polynomial $f$ of degree at most $m$ nonnegative on $[-\gamma,\gamma]$ gives a sum of squares for $f(B_s)$ through degree $4m+8$. To see this, factor over the reals. Interior roots have even multiplicity, positive irreducible quadratics are sums of squares, and the remaining roots give nonnegative affine factors after choosing signs. Expand each such factor as a nonnegative combination of $\gamma\pm t$. In each term pair powers of equal signs into squares. At most two unpaired factors remain, each costing four extra degrees after substitution. The zero polynomial is immediate.

Products of sums of squares add their degrees. If $1\pm J_i$ are sums of squares through degree eight for $i=1,2$, use

$$
 2(1\pm J_1J_2)=(1+J_1)(1\pm J_2)+(1-J_1)(1\mp J_2).
$$

Consequently $|\Phi(f(B_s)J_1J_2)|\le\Phi(f(B_s))$ at degree $4m+24$. Either word may be replaced by 1. This explains the degree budget.

## A polynomial with small differential error

For the moment assume a real polynomial $Q$ of degree $m$ satisfies $Q(0)=1$ and

$$
 Q(t)\ge0,\qquad 0\le R(t)=Q(t)-Q'(t)\le\delta(1+Q(t))
 \quad (|t|\le\gamma),\qquad 0<\delta<1/2.
 \tag{1}
$$

The construction below gives explicit rational tests. Let $J(Z)=H(X)$ or 1 and set

$$
 G_J(s)=\Phi[J(P Z_s)Q(B_s)],\qquad K(s)=G_1(s).
$$

Since the translations commute with their own generators, $\partial_s B_s=D_A B_s+D_A\mathcal V(Z)$ and $\partial_s J(P Z_s)=D_A[J(P Z_s)]$. Applying integration by parts to the product of degree at most $4m+4$ gives

$$
 G_J'(s)=-\Phi[J(P Z_s)(D_A\mathcal V(Z)) R(B_s)].
$$

The polynomial tests, applied to $R$ and $\delta(1+Q)-R$, show

$$
 K(s)\ge0,\qquad |G_J'(s)|\le C\delta(1+K(s)).
 \tag{2}
$$

**Joining two successive prefixes.** Average the two possible values of $G_J(1)$ for the two choices of $P$ separately over independent Haar endpoint translations. The two averages are equal. For fixed $X,Y$ the refreshed pair of $e$-links is independent Haar, so swapping that pair leaves its distribution unchanged. The subtracted energy $\mathcal V(Z)$ is the same in both expressions. This is an identity between averaged polynomials in the quotient, valid before applying $\Phi$.

Let $K_*$ be the supremum of $K$ over all steps, paths above and choices of prefix. It is finite by compactness and continuity. Each consecutive pair of unrotated prefixes differs by at most $2C\delta(1+K_*)$ by (2) and the common average. Starting with $K=1$, reaching any intermediate point needs at most $2M+1$ single path lengths. This counts at most $2M$ to reach an unrotated prefix and one more for its individual path.

Set $a=(2M+1)C\delta<1$. Then $K_*\le1+a(1+K_*)$. Telescoping (2) for $H$ from the empty prefix to the full swap, where $B=0$ in both cases, gives

$$
 \boxed{|\Lambda(H)-u_L(b)|\le a(1+K_*)\le \frac{2a}{1-a}.}
 \tag{3}
$$

This proof compares one observable at one coupling. It does not require an integral over couplings.

## Constructing the polynomial

Choose $0<p<q<1$ with $2p^2<1$, and write

$$
 \alpha=1-2p^2,\quad z=\frac{\alpha+q^2}{1-q^2}>1,\quad
 \ell(v)=\log\frac{1+v}{1-v}.
$$

Given an integer $k>0$, choose even $m$ with

$$
 m\ge 2p\gamma,\qquad m\ell(q)-z\gamma\ge k,\qquad
 m(\ell(q)-\ell(p))-(z-1)\gamma\ge k .
 \tag{4}
$$

Write $T_j(\cos t)=\cos(jt)$ and define

$$
 r(x)=T_{m/2}\left(\frac{2x+(1-\alpha)\gamma}{(1+\alpha)\gamma}\right)^2,\quad
 I=\int_0^\infty e^{-t}r(t)\,dt,\quad
 Q(x)=\frac1I\int_0^\infty e^{-t}r(x+t)\,dt.
$$

This is a polynomial since the integrals of $t^j$ are $j!$ with that weight. It is nonnegative, $Q(0)=1$, and integration by parts gives $R=r/I$. For $x\in[-\gamma,\gamma]$,

$$
 \frac{R(x)}{1+Q(x)}
 \le\frac{r(x)e^{-\max(x,0)}}{\int_{\gamma}^{\infty}e^{-t}r(t)\,dt}.
$$

Indeed $I$ contains the denominator, and $I Q(x)=e^x\int_x^\infty e^{-t}r(t)\,dt$.

On $[-\gamma,\alpha\gamma]$ the numerator is at most one. Above that interval let $w(x)$ be the inverse hyperbolic cosine of the argument of $T_{m/2}$. Then

$$
 e^{mw(x)}/4\le r(x)\le e^{mw(x)},\qquad
 w'(x)=1/\sqrt{(x+\gamma)(x-\alpha\gamma)}.
$$

In particular $w(\gamma)=\ell(p)$ and $w(z\gamma)=\ell(q)$. By the first inequality in (4), $mw(x)-x$ is increasing up to $\gamma$ on this part of the interval. The numerator is at most $\max(1,e^{m\ell(p)-\gamma})$. Integrating over $[z\gamma,z\gamma+1]$ bounds the denominator below by $e^{m\ell(q)-z\gamma-1}/4$. Thus (1) holds with $\delta=12e^{-k}$ whenever this is less than $1/2$. The inequality $e<3$ follows from its factorial series.

For fixed admissible $p,q$, taking $k$ of order $1+\log(1+MC)+\log(1/\varepsilon)$ gives (3) below $\varepsilon$ and allows $m=O(\gamma+k)$. This proves the stated degree estimate.

## Explicit sizes at 6.4

The [checker](check_moments.py) enumerates the affected faces at every step on the three tori and certifies the following sufficient degrees for error below $10^{-10}$ per endpoint. It bounds $\ell(v)$ by the first 25 positive terms of $2\operatorname{atanh}v$ from below, uses $\ell(q)-\ell(p)=\ell((q-p)/(1-pq))$, and bounds $e$ below by its degree-14 Taylor sum.

| Side | Peak faces | $1000p$ | $1000q$ | $k$ | $m$ | Total degree $D$ |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 459 | 455 | 486 | 41 | 8,974 | 35,920 |
| 6 | 1,455 | 465 | 482 | 43 | 27,732 | 110,952 |
| 8 | 3,347 | 470 | 483 | 44 | 63,046 | 252,208 |

The checker verifies constants and example cut sizes. The general argument above is a mathematical proof submitted for review. None of the full moment programs at these sizes has been solved.
