# Coupling interpolation nodes on a reflection plane

A [scalar boundary test](delete35.md) multiplies a conditional square by a nonnegative remainder of exponential interpolation. Taking two such tests separately discards the correlation of the two half-functions. We can retain this correlation at **no extra character degree**. The result below works with any finite number of interpolation nodes. The [integer implementation](../src/paired35.py) uses two.

## A positive matrix of remainders

Let $b>0$, $w(x)=e^{b x}/c$ for a positive constant $c$, and $-1/2\le x\le1$. Fix either endpoint $a=-1/2$ or $1$, and let $\sigma=1$ at the left endpoint and $-1$ at the right. For interior nodes $u_i$ define $P_{ij}$ to be the quadratic interpolating $w$ at $a,u_i,u_j$, with a derivative at a repeated node. Write

$$
 t_{ij}=\tfrac b2(u_i-u_j),\qquad
 K_{ij}(x)=\sigma\frac{t_{ij}}{\sinh t_{ij}}\,[w(x)-P_{ij}(x)] ,
$$

where the ratio at zero is one. **For each $x$, $K(x)$ is positive semidefinite.**

The interpolation identity is

$$
 \sigma[w(x)-P_{ij}(x)]
 = |x-a|(x-u_i)(x-u_j) w[x,a,u_i,u_j] .
$$

Here the divided difference on the right is the integral of
$b^3\exp(b(\lambda_0 x+\lambda_1 a+\lambda_2 u_i+\lambda_3 u_j))/c$
over the nonnegative simplex with $\sum\lambda_k=1$, using three free coordinates, of volume $1/6$. To obtain the formula in each order, integrate first over the split of the total mass of the first and last nodes. The fundamental theorem of calculus gives the difference of the two lower-order integrals divided by the difference of these nodes. Start with the order-zero value and extend by continuity to coincident nodes. The interpolation identity follows from the same divided difference recursion.

Condition on $s=\lambda_2+\lambda_3$. Averaging the exponential in the uniform split of this mass gives the factor

$$
 e^{bs u_i/2} e^{bs u_j/2}\frac{\sinh(s t_{ij})}{s t_{ij}} .
$$

All remaining factors in the measure are nonnegative and independent of the node indices. Including the prefactor of $K$ and removing the diagonal factors, it suffices that

$$
 f_s(t)=\frac{\sinh(st)}{s\sinh t},\qquad 0\le s\le1
$$

be a positive semidefinite kernel on differences. Use continuous limits at zero. For two nodes this follows immediately from $0\le f_s(t)\le1$ by the positive series for $\sinh t/t$. Thus the two-node assertion does not need the following general argument.

For any number of nodes put

$$
 S_n(t)=\frac{(1+t/(2n))^{2n}-(1-t/(2n))^{2n}}{2t}.
$$

It has constant term one, even degree $2n-2$, and roots $\pm i\,2n\tan(k\pi/(2n))$, $1\le k<n$. Indeed the quotient of the two binomial bases is a $2n$-th root of unity, with $1,-1$ excluded. This accounts for every root. Consequently $S_n(st)/S_n(t)$ is a product of factors

$$
 s^2+\frac{1-s^2}{1+(t/r)^2},\qquad r=2n\tan(k\pi/(2n)).
$$

Each is positive semidefinite on differences because the reciprocal term is $\int_0^\infty e^{-v}\cos(vt/r)\,dv$, an average of cosine Gram kernels. Entrywise products preserve positivity by tensoring the Gram vectors. Now $S_n(t)\to\sinh(t)/t$, so the ratios converge entrywise to $f_s(t)$. Positivity is preserved in this limit. Reinstating the diagonal factors $e^{bs u_i/2}(x-u_i)$ and integrating proves the claim.

## Projection onto the six labels

Use the first of the four plane faces for $K(x)/w(x)$. On the other three use the same I, V or T factors as in the scalar calculation. Use a separate half-function for each of the two matrix rows. Conditional site reflection gives a nonnegative joint quadratic form. All entries use just the normalized Wilson weight and the characters in $1,x,x^2$. Thus the resulting row uses only the existing vertex orbit masses. The mixed entry is charged twice since these plane factors give a real symmetric mixed block after averaging. Indeed the two-node kernel is real symmetric, the other factors are Hermitian and all character products have real coefficients and real expectations by charge conjugation.

In the two-node case one may replace the off-diagonal multiplier by any nonnegative lower bound on $t/\sinh t$. This only decreases the magnitude of the mixed entry of a positive semidefinite two-by-two matrix. For $u_i=i/20,u_j=j/20$ the code bounds $\sinh t/t$ from above by its series through order 40 with the remaining positive terms bounded geometrically using $t^2/(42\cdot43)$. This weakening is used only for two nodes, since independent entrywise weakening need not preserve larger matrices.

The diagonal entries use the same Hermite formulas as the scalar tests. For the mixed polynomial, the coefficient of $w(r)$ is $(x-p)(x-q)/[(r-p)(r-q)]$ where $p,q$ are the other two nodes. The [generator](../src/paired35.py) encloses the exponential and character constants in rational intervals, contracts each of the three terms separately, and uses directed upper rounding on nonnegative orbit masses. Each 64-bit contraction before interval weighting has absolute partial sums bounded by $7^6 3^3 10000^2<2^{63}$. The factor of two for the mixed term is applied in Python integers.

## An obstruction invisible to every scalar test

Here is a local example for the function space spanned by $1,x,x^2,w(x)$. Take $b=6.4$, $c=1$, $a=-1/2$, $u_1=0$, $u_2=1/2$. For a function $g$ set

$$
 D(g)=\operatorname{diag}\left(\frac{g(a)+g(u_1)}2,\frac{g(a)+g(u_2)}2\right).
$$

Define a real symmetric matrix-valued linear functional $M$ by $M(g)=D(g)$ on quadratics and

$$
 M(w)=D(w)+\begin{pmatrix}\epsilon&\eta\\\eta&\epsilon\end{pmatrix},
 \qquad \epsilon=10^{-4},\quad \eta=10^{-3}.
$$

**Every unit vector $v$ gives a scalar functional $v^*M(\cdot)v$ represented by a probability measure on the interval. The matrix functional has no common positive matrix-valued representing measure.**

First, the lower and upper Hermite remainders are both bounded below by $\tfrac12|x-a'|(x-u)^2$ for either endpoint $a'$ and any contact $u$. Indeed $b^3e^{-b/2}/6>1/2$ by $e^{3.2}<3^4$. For the lower remainder, the two diagonal entries after applying $M$ exceed or equal $\epsilon+(u_i-u)^2/8$. The determinant is at least $\epsilon/64-\eta^2>0$ because $(u_1-u)^2+(u_2-u)^2\ge1/8$. For the upper remainder each diagonal entry is at least

$$
 \tfrac18[(a-u)^2+(u_i-u)^2]-\epsilon\ \ge\ 1/64-\epsilon>\eta .
$$

Thus all these separate remainder matrices are positive.

To see that this covers *every* scalar test in the specified function space, fix a unit vector and let $m_1,m_2$ be its first two moments. These arise from a mixture of the two diagonal measures, so $a<m_1<1$ and $m_1^2\le m_2\le(1+a)m_1-a$. The two probability measures on

$$
 \left\{a,\frac{m_2-am_1}{m_1-a}\right\},\qquad
 \left\{\frac{m_1-m_2}{1-m_1},1\right\}
$$

with weights chosen to give mean $m_1$ also give second moment $m_2$ by expansion. The displayed moment inequalities place the points inside the interval, bracketing $m_1$. The lower Hermite polynomial at the first interior point and upper one at the second give the exact exponential integrals for those measures. The prescribed scalar exponential moment is between them, by the separate remainder matrices. A convex mixture realizes all four prescribed moments.

Finally apply the two-node test with the left endpoint to the first coordinate vector at $u_1$ and the **negative** second coordinate vector at $u_2$. Both diagonal contributions are exactly $\epsilon$ because the polynomials interpolate the diagonal measures. The mixed polynomial contributes zero in the off-diagonal coordinate, leaving the total

$$
 2\epsilon -2\eta\,\frac{1.6}{\sinh(1.6)}<0 .
$$

Even the rational lower multiplier in the checker exceeds $1/2$. A positive matrix-valued representing measure would give a nonnegative value on this pointwise positive matrix. This proves strictness for the local function space. The example is not claimed to be a full lattice assignment.
