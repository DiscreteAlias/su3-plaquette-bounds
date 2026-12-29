# One local moment program for every larger torus

At a fixed $b>0$, write $p_\infty$ for the infinite-volume pressure normalized per plaquette as in the [periodic comparison](pointwise.md). The following construction uses only moments on a block and its incident faces. No partition function is needed as an input to the program.

**Result.** For even $n\ge4$ let $l_n,h_n$ be the minimum and maximum of the common interior plaquette mean in the program below, at the prescribed degree $D_n=O_b(n^3)$. Then

$$
 l_n\le u_L(b)\le h_n\qquad\text{for every even }L\ge n+2,
$$

and at every $b>0$,

$$
 \boxed{\lim_{n\to\infty} l_n=p'_{\infty,-}(b),\qquad
        \lim_{n\to\infty} h_n=p'_{\infty,+}(b).}
$$

At a differentiability point the two answers coincide. The result allows a corner, including at 6.4. It does not prove convergence of the smaller lists of selected inequalities used for the numerical bounds.

## The program

Take all positive links with origins in $\{0,\ldots,n-1\}^4$ and call them block links. Include in $X$ every link of every plaquette touching at least one block link, with ordinary lattice coordinates and no periodic identifications. Use the [complete polynomial quotient, normalization and positivity conditions](moments.md) on all these links. Impose integration by parts for every **block** link, allowing test polynomials in all of $X$ through degree $D_n-4$. Use the potential $V_X=b\sum_{\rm touching}h$. Every plaquette derivative at a block link is included. Require the expectations of all interior plaquettes to equal one common variable $u_\Lambda$. A plaquette is interior if all its links are block links.

All these conditions hold for the restriction of a true periodic Gibbs state as soon as $L\ge n+2$. The block and halo fit because link origins lie in $[-1,n]^4$. Haar integration by parts and lattice symmetries give the equations. In particular the extrema are attained, by the compactness argument for the finite program.

Write

$$
 N=6n^4,\quad I=6n^2(n-1)^2,\quad
 B_Y=N-I,\qquad B_X=6(4n^3-n^2).
$$

There are $I$ interior faces. For each pair of directions the bases of touching faces are all $n^4$ block sites and two outside layers of $n^3$ sites, one in each negative direction. Subtracting the interior gives $B_X$ noninterior touching faces. There are $B_Y$ missing faces compared with a periodic box.

## Swapping with an open box

Let $Y$ have the same $M=4n^4$ block links and true Gibbs law $\mu$ for $V_Y=b\sum_{\rm interior}h$ with no other interactions. Unused outgoing boundary links here have independent Haar law. Put

$$
 \gamma_0=3b B_X/2,\quad
 C_n^\circ=3n^3-n^2-n+2,\quad
 \gamma=\gamma_0+3bC_n^\circ,\quad C=60b .
$$

Use the prefix order, polynomial $Q$, and comparison (2) of the [two-copy proof](moments.md) with joint potential $V_X+V_Y$. The exterior links of $X$ stay fixed. All noninterior terms together contribute at most $\gamma_0$ in absolute value, with the same sum-of-squares bound. On interior faces the terms cancel unless affected. There is no wrap interface. In dimension $d$ the normal faces have $(d-1)(n-1)n^{d-2}$ transverse positions. The incoming and outgoing interfaces cost at most one per position plus one for the active link, by the same slice argument. Starting at zero for $d=1$, summing these counts and the three extra units gives $C_n^\circ$. At a complete unrotated swap only the noninterior terms remain.

Choose any fixed admissible $p,q$ in formula (4) there. Choose $k$ with $\delta=12e^{-k}<1/2$ and $a=(2M+1)C\delta$ small enough that

$$
 E=2a/(1-a)\le 1/n,\qquad 0<a<1 .
$$

Take the least even $m\ge2$ satisfying (4) with the present $\gamma$, and $D_n=4m+24$. One may take $k=O_b(\log n)$, so $D_n=O_b(n^3)$. Rational lower bounds on the logarithms in (4) also work. The number of variables can grow much faster than the degree.

Write $H=F/N$ where $F$ is the sum of the $I$ interior observables, in either copy. The same argument works for this average since its weights are nonnegative and sum to at most one. At the complete swap let $B$ denote the new joint potential minus the original one and define

$$
 g(Y)=\Lambda_X[Q(B(X,Y))],\qquad d=\int g\,d\mu.
$$

By the telescoping bound for the two tests $1,H$ we obtain

$$
 |d-1|\le E,\qquad
 \left|\int H(Y)g(Y)\,d\mu(Y)-\Lambda_X H(X)\right|\le E.
$$

For each fixed $Y$ the univariate positivity test applies on $[-\gamma_0,\gamma_0]$ to $B$. In fact $0\le Q(t)\le e^{\max(t,0)}$ there. For $t\ge0$ use $Q'\le Q$ and $Q(0)=1$. For $t\le0$ integrate $Q'\ge(1-\delta)Q-\delta$ back from zero, giving $Q(t)\le [\delta+(1-2\delta)e^{(1-\delta)t}]/(1-\delta)\le1$. Therefore $0\le g(Y)\le e^{\gamma_0}$ even for a moment functional without a representing measure.

Define the genuine probability law $d\nu=g\,d\mu/d$. Then

$$
 |\mathbb E_\nu H-\Lambda_X H|\le 2E,\qquad
 \log\left\|\frac{d\nu}{d\mu}\right\|_\infty\le\gamma_0-\log(1-E).
$$

For the first inequality use $|\mathbb E_\nu H|\le1$ to charge the change of normalization. Only the true second copy has been tilted.

## Secants of the limiting pressure

Let $o_n(t)=\log\int e^{tF(Y)}dY/N$ denote the open pressure, with product Haar measure. For every $t\ge0$,

$$
 p_\infty(t)-tB_Y/N\le o_n(t)\le p_\infty(t).
$$

Indeed the periodic box adds $B_Y$ terms bounded by one and its pressure is at least the limiting pressure. For the upper bound tile a periodic box of side $jn$ by $j^4$ independent open boxes, $j\ge2$. Each omitted plaquette contains an unused outgoing boundary link exactly once. Its conditional mean over the unused Haar links is zero. Jensen's inequality on those links shows that adding all the omitted terms cannot lower the partition function. Take $j\to\infty$.

For $0<r<b$ apply Jensen to $e^{\pm r F}$ under $\nu$ and then use the density bound against $\mu$. This gives

$$
 \pm r N\mathbb E_\nu H
 \le N[o_n(b\pm r)-o_n(b)]+\gamma_0-\log(1-E).
$$

Combine this with the open pressure bounds and $|u_\Lambda-\Lambda_X H|\le B_Y/N$ to obtain

$$
 \frac{p_\infty(b)-p_\infty(b-r)}r-\Delta_n
 \le u_\Lambda \le
 \frac{p_\infty(b+r)-p_\infty(b)}r+\Delta_n,
$$

$$
 \Delta_n=2E+B_Y/N+
 \frac{\gamma_0-\log(1-E)+bB_Y}{rN}.
$$

Taking $r=n^{-1/2}$ for sufficiently large $n$ gives $\Delta_n=O_b(n^{-1/2})$. This controls the error relative to the two secants. There is no assumed rate for the secants to approach the derivatives.

For the reverse inclusions fix the finite program at $n$. Take a sequence $s\downarrow0$ and arbitrarily large even tori with $L\ge n+2$ chosen so the pressure errors at $b,b+s,b+2s$ are $o(s)$. Their Gibbs means at $b+s$ lie between the two consecutive secants by convexity. Both tend to $p'_{\infty,+}(b)$ by the definition of the one-sided derivative. A converging subsequence of their finite moment vectors exists by compactness. Its limit satisfies all equations at $b$ because the coefficients are continuous. Use $b-2s,b-s,b$ for the left derivative. Both derivative values therefore lie in every interval $[l_n,h_n]$, proving the claim.

## What a finite proof of a uniform target would require

For a strict target $t$, it suffices to establish $l_n>t$ once and to prove the finitely many lower bounds for even sides $4$ through $n$ using the [periodic programs](moments.md). Conversely this procedure succeeds at some finite sizes and degrees if every such finite-volume mean exceeds $t$ and $p'_{\infty,-}(b)>t$. A jump with lower derivative at or below the target could obstruct this particular test even if every periodic box passes it.

At rational $b,t$ every strict success here admits a rational certificate. To see this, work in the degree-$D$ quotient modulo the linear span of homogeneous test equations (keep the constant 1 as the normalization observable). Choose a column $v$ of basis functions through degree $D/2$ by rational elimination on the Haar Gram matrix. The cone of classes of $v^T Gv$ with $G$ positive semidefinite is closed. Indeed the true Gibbs restriction has strictly positive density on the group, so its Gram matrix on this basis is positive definite. Applying that functional to a convergent sequence of classes bounds the traces of their positive Gram representatives, giving a convergent subsequence. Every nonzero functional nonnegative on the cone has strictly positive value at 1 by the moment bounds in the finite proof before normalization. Finite-dimensional separation therefore puts the objective minus $t$ in this cone whenever the minimum is strictly larger. One can first subtract a small positive rational multiple of $v^Tv$ and retain that strict inequality by compactness. Adding it back gives a positive **definite** Gram representative. The equations for that representative and the equality multipliers are rational linear equations. Rational solutions are dense in their real affine solution space by elimination, so one can preserve positive definiteness.

This is a completeness statement with a specified margin condition. No such certificate at the proposed target at 6.4 has been obtained.
