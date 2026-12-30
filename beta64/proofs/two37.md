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
