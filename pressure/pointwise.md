# Bounding a pointwise plaquette by two periodic geometries

The argument below uses finite partition functions. It gives a separate way to bound the plaquette at one coupling. It makes no convergence claim for a selected list of loop or transfer inequalities.

Write $p_{s_1,s_2,s_3,s_4}(b)$ for $\log Z/(6s_1s_2s_3s_4)$ on a periodic four-dimensional box, with probability Haar measure and Wilson weight $w(U)=\exp(bh(U))$, $h(U)=\operatorname{Re}\operatorname{Tr}(U)/3$, $b\ge0$. Give each site one positive link per direction and count each positive coordinate plane once there. At length two this keeps the two parallel links distinct. All lengths below are at least two. Set

$$
p_n=p_{n,n,n,n},\qquad q_{m,n}=p_{m,n,n,n},\qquad c(b)=\int w(U)\,dU.
$$

### Uniform volume comparison

For integers $2\le m<n\le L$, define

$$
A=\left(\frac n{n-m}\right)^4,\qquad
E_n(b)=\min\left\{(A-1)(q_{m,n}(b)-p_n(b)),\
   \frac{2[b-\log c(b)]}{n}\right\}.
$$

Then the pressure has a limit $p_\infty$ and

$$
p_n(b)-E_n(b)\ \le\ p_\infty(b)\ \le\ p_L(b)\ \le\ p_n(b).
\tag{1}
$$

One can take the minimum over several $m$. The first term uses only two geometries. The second guarantees convergence regardless of the measured pressure difference.

**Transfer proof.** Start with a strictly positive weight that is a polynomial in $h$ with nonnegative coefficients. In one transfer direction let $V$ be the number of sites in a slice and $U$ its $3V$ spatial links. Denote the product of the spatial face weights on that slice by $D(U)$ and the single-face Haar mean by $c$. The product kernel

$$
K(U,U')=\prod_e w(U_e U_e'^*)
$$

is positive semidefinite and of finite rank. Indeed $h(U_e U_e'^*)$ is an inner product in real matrix coordinates and products of such kernels are tensor inner products. Integrating the links between slices averages the primed slice over site gauge transformations $U'_{xy}\mapsto g_x U'_{xy}g_y^*$. This is an orthogonal projection $P$. Simultaneous gauge transformations leave $K$ unchanged, so $K$ commutes with $P$. The positive operator

$$
T=\sqrt D\, KP\sqrt D
$$

has $Z_s=\operatorname{Tr}T^s$ for a periodic length $s$ in this direction. Multiplying the kernels around the cycle puts precisely one factor on each face. All trace integrals here follow from finite sums of separable kernels.

Let $\lambda>0$ be the largest eigenvalue of $T$. The constant function is an eigenvector of $KP$ with eigenvalue $c^{3V}$. By positivity, testing $T$ on $\sqrt D$ gives $\lambda\ge c^{3V}\int D$. The diagonal kernel gives $\operatorname{Tr}T\le(\max w)^{3V}\int D$. Consequently

$$
\lambda^s\le Z_s\le\lambda^{s-1}\operatorname{Tr}T.
$$

Write $f(s)=\log Z_s/(6Vs)$ with the transverse lengths fixed. The unnormalized $\ell^s$ norm of the eigenvalues decreases with $s$, so $f$ decreases. For $s\ge n$ the last display gives

$$
0\le f(n)-f(s)\le \frac{\log(\max w/c)}{2n}.
$$

Also $s f(s)$ is convex by the log-sum-exp formula. For $s\ge n>m$ its secant from $m$ to $n$ has slope at most $\log\lambda/(6V)$, by letting the right endpoint of a further secant tend to infinity. Hence

$$
f(s)\ge a f(n)-(a-1)f(m),\qquad a=\frac n{n-m}.
\tag{2}
$$

These finite-volume comparisons pass to the Wilson weight by uniform approximation with $(1+bh/k)^k$, integers $k>b$. This also avoids any infinite-rank trace assumption.

For the analytic term of (1), lengthen each of the four sides in turn and sum the error bounds. For the other term, start at $L^4$ and shorten one side to $n$ at a time. In each application of (2), the subtracted pressure $f(m)$ is at most $q_{m,n}$ since all other lengths are at least $n$. Iterating yields

$$
p_L\ge a^4 p_n-(a^4-1)q_{m,n}.
$$

Pressure is bounded and decreasing in each length. Taking the limit proves (1). For the Wilson weight, Jensen gives $\log c(b)\ge0$ since $\int h=0$.

### What converges at a fixed coupling

For $b>0$, choose $0<r<b$. At every $L\ge n$ the normalized plaquette $u_L=p_L'$ belongs to

$$
\left[
\frac{p_n(b)-E_n(b)-p_n(b-r)}r,\quad
\frac{p_n(b+r)-p_n(b)+E_n(b)}r
\right].
\tag{3}
$$

Indeed each pressure is convex in $b$ by the variance identity. Use (1) in the backward and forward secants at $L$. The same interval contains the entire thermodynamic subgradient interval $[p'_{\infty,-}(b),p'_{\infty,+}(b)]$.

The left endpoint of (3) lies below the corresponding infinite-volume backward secant by at most $[E_n(b)+E_n(b-r)]/r$. The right endpoint lies above its forward counterpart by at most $[E_n(b)+E_n(b+r)]/r$. Thus as $r\to0$ and $nr\to\infty$, both endpoints converge pointwise to the respective one-sided derivatives, including at $b=32/5$. At $b=0$ the finite plaquette vanishes by Haar integration and $0\le p_\infty(b)\le p_n(b)$ gives the right derivative zero there.

If $p_\infty'$ exists and varies from its value at $b$ by at most $M|x-b|^\alpha$ in this window, each endpoint error is at most

$$
M r^\alpha+\frac{4(b+r)}{nr}.
$$

The bound (3) itself requires no such assumption. At a corner the limiting width is the derivative jump. We have neither proved differentiability at $32/5$ nor identified the limit of $u_L$ there if a corner occurs.

### A finite arithmetic target for the pressure increment

The script [check_pointwise.py](check_pointwise.py) supplies two choices of positive-coefficient polynomials $W_{b,d}(h)$ at $b=6,32/5$. For $-1/2\le h\le1$ it checks

$$
(1-\epsilon)e^{bh}<W_{b,d}(h)<(1+\epsilon)e^{bh}.
$$

The lower end of the $h$ interval follows by writing the eigenphases as $x+y,x-y,-2x$. The real trace is $2\cos x\cos y+2\cos^2 x-1\ge-3/2$.

| Degree $d$ | $\epsilon$ | $B$ |
|---:|---:|---:|
| 10 | $1/2000$ | 1.236281397 |
| 18 | $1/4000000000$ | 1.235045734 |

Write $Z_{4,d}(b)$ and $Z_{2,4,d}(b)$ for the polynomial partition functions on $4^4$ and $2\times4^3$ respectively. For either row, a sufficient test for $p_L(6.4)-p_L(6)>0.211108$ on **every** $L\ge4$ is the single rational inequality

$$
\boxed{
 Z_{4,d}(6.4)^{16}>
 B^{1536}\, Z_{2,4,d}(6.4)^{30}\,Z_{4,d}(6).
}
\tag{4}
$$

Apply the two-geometry part of (1) directly to the polynomial models, once from below with $m=2,n=4$ and once from above. There are $1536$ and $768$ plaquettes, so $A=16$ and the rectangular exponent becomes $2(A-1)=30$. Transfer positivity of the approximants lets us charge the weight errors only at the final volume. Therefore (4) implies that the Wilson pressure increment exceeds

$$
\log\left(B\frac{1-\epsilon}{1+\epsilon}\right)>0.211108.
$$

By convexity this would imply $u_L(6.4)>0.527770$. **The partition sums in (4) have not been evaluated.** A failed sufficient test would leave the physical target open. Larger $n$ can be used in (1) if smaller volumes are treated separately.

For a fixed smaller volume with $M_0=6L^4$ faces, the plaquette expectation with polynomial weights differs from $u_L$ by at most $3M_0\epsilon/[4(1-\epsilon)]$. Interpolate linearly between the two log weights. The derivative of the expectation is a covariance of quantities with ranges at most $3/2$ and $M_0\log((1+\epsilon)/(1-\epsilon))$. Cauchy–Schwarz and the bound on variance by a quarter of squared range give the estimate. At $L=4$ the degree-18 error is below $2.881\times10^{-7}$, conditional only on evaluating the polynomial expectation.

The finite integrals are rational. A monomial in links and conjugates integrates link by link through the Haar projection on tensor products of the fundamental and conjugate spaces. The invariant space is the joint kernel of the derived actions of a traceless skew-Hermitian basis with Gaussian rational entries. This suffices because each SU(3) matrix is an exponential of a traceless skew-Hermitian matrix, by choosing eigenphases summing to zero. Orthogonal projection onto such a kernel uses Gaussian rational operations, and the integral here is real. This is a finiteness statement. The contraction cost can be very large.

### Checking the constants

Run `python3 -I -B -S check_pointwise.py` with assertions enabled. The approximate coefficients were located by a relative-error exchange procedure. No optimality is required. To check them, bound the exponential by its degree-42 Taylor polynomial plus or minus its absolute geometric tail at $b$. Both resulting polynomial differences have strictly positive Bernstein coefficients after dyadic subdivision. The checker uses $h=-1/2+3t/2$ and the degree-$N$ Bernstein coefficients $\binom{k}{j}/\binom{N}{j}$ of $t^j$ at index $k\ge j$, zero otherwise. Each midpoint subdivision is done in integers up to a common positive scale. A positive-term partial sum of $2\operatorname{atanh}((x-1)/(x+1))$ checks the last logarithm from below. The test also rejects a corrupted coefficient.
