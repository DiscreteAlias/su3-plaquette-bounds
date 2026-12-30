# What can be proved with the earlier linear combinations?

Here we match **every** complex moment entry of the [four incident faces](trace39.md). One positive measure suffices for all products, including the odd entries between the axial sectors. This is an upper test on a particular projection. For the entire lattice program see the [separate full witnesses](ceiling39.md).

## Which constraints remain in the projection?

Through the third complex certificate there are 171,154 inequalities. Of these, 4,213 use only the 1,523 vertex coordinates $p$. Keep all 4,213, the nonnegative normalized vertex simplex, and the unrestricted complex measure matching the vertex data. Also retain 23 linear inequalities derived as follows.

For each of the [23 certificates through edge39](../src/results33.py), hold fixed the coefficients of the signed equations, normalization, and inequalities that use variables outside $p$. Discard the multipliers on the 4,213 vertex inequalities. Write $q$ for the resulting column totals, with each row divided by its maximum absolute coefficient as in the multiplier check. Let $a$ be the normalization multiplier. Then

$$
 q_y y+q_1+q_p\cdot p+\sum_j q_j x_j\ge a .
$$

Here $y$ is the charge, and $x_j$ runs over the other nonnegative variables. The two earlier integer checks prove $q_j\le0$. Discarding vertex rows leaves those coefficients unchanged. Each $q_y$ is positive. Thus the required projected inequalities are

$$
 y\ge g(p)=\frac{a-q_1-q_p\cdot p}{q_y}.
$$

Use all 23 functions $g$. One can still price the vertex inequalities freely and use any valid test of the complex measure. This projection allows all vertex coordinates to change. It loses the separate constraints on the other coordinates.

The [rational point and matrix data](../data/projection39.zip) pass all 4,213 comparisons strictly. The [checker](../src/tensor39.py) bounds each $g$ from above by rounding every contribution to $q_y,q_1,q_p$ **downward** to an integer, checking the resulting denominator and numerator are positive and using $p\ge0$. This rounding is in the opposite direction from the original lower certificate. Only 10,010 retained rows touch the charge, the normalization column or a vertex coordinate.

Writing $\underline t,\underline\delta$ for the fixed lower endpoints used in the objective, this gives

$$
 \underline t+\underline\delta\max g(p)<0.50251161630032.
$$

Consequently even a complete solution of this projected problem cannot reach 0.52776954201452. To exceed the displayed ceiling, change how the nonvertex constraints are combined or incorporate additional information. The full problem allows that change.

## One measure with all the required moments

Write $z=(4s-3)/9$ and use $(1,z,z^2,w,t^2,t,zt)$, an invertible change of basis in the functions of the complex trace $s+it$. The support on each face consists of five real values and four conjugate pairs. The five real traces $-1,-0.2,0.82,1.95,3$ are attained by diagonal elements with eigenvalues $1,e^{ia},e^{-ia}$. For $s=-1.5,-0.94,-0.13,1.30$, set

$$
 r=\sqrt{2s+3},\qquad t=\pm\frac{\sqrt{(3-r)^3(1+r)}}{2}.
$$

These are traces of diagonal elements with eigenvalues $e^{ia},e^{ia},e^{-2ia}$, where $\cos a=(r-1)/2$. The checker uses integer square roots for the enclosures. All four faces use this same set of 13 points.

Take the 13 to the fourth power ordered tuples and group them under the eight pair symmetries and simultaneous conjugation. The checker counts 2,206 orbits. Each supplied symmetric matrix has denominator $10^{37}$. Divide it uniformly over the orbit. Under conjugation flip the signs of the two odd coordinates on both matrix axes. If a tuple is equivalent to its conjugate under the pair symmetries, average the two matrices. This kills the cross terms of that orbit only. Every orbit size divides 16.

The independent check contracts four axes successively, without using the numerical interpolation or its scaling. For the prescribed moments, expand the ordered vertex masses with their reflected axial index conjugated. Use the [character coefficients](trace39.md#matching-rule-and-symmetry), removing the factor $-i$ from each odd function. In the upper triangle, a product with $j$ odd functions acquires the real sign $(-1)^{\lfloor j/2\rfloor}$ on the allowed axial entries. For odd $j$ the conjugated odd axial coordinate contributes $i$. The other entries vanish by charge conjugation. The verifier uses symmetric rounding to preserve these cancellations exactly. For the proposed moments, apply the actual real function values to the orbit matrices.

## Exact repair of the moment equations

All components of the character expansions and function tables have integer centers at scale $K=10^{40}$, each within one unit. The checker bounds the Haar coefficients using the degree-88 positive character expansion and bounds each exponential by the degree-90 Taylor sum with a geometric bound on the absolute tail. Every component has absolute value below 256. The scaled product error is at most $4(256K)^3$ by telescoping. Multiply this by the sum of absolute masses for each scalar entry on both sides of the comparison. Combining both error bounds with the observed residual gives a uniform entry error $\epsilon$ below $1.62\cdot10^{-29}$.

Keep the seven nodes with zero-based indices $(0,3,4,5,7,9,11)$, using the order above with the positive imaginary traces first. Let $F$ be their function matrix with functions as rows. A rational proposed inverse $B$ is checked by bounding $\|I-BF\|_\infty$ including errors in $F$. The bound $\|B\|_\infty/(1-\|I-BF\|_\infty)<4$ proves invertibility and $\|F^{-1}\|_\infty<4$. The floating-point step only suggests $B$.

For each symmetric matrix entry solve the exact residual on the ordered seven-node tuples using $(F^{-1})^{\otimes4}$. Every correction has magnitude at most $4^4\epsilon$. A symmetric seven-by-seven matrix with this entry bound has operator norm at most $7\cdot4^4\epsilon$. Before splitting each orbit the verifier therefore subtracts an identity matrix scaled by $16\cdot7\cdot4^4\epsilon$, rounded upwards. All guarded matrices pass the integer leading-minor test. The correction preserves positive definiteness, including at the smallest ordered masses. Averaging over the symmetries again preserves all prescribed moments and positivity.

Thus all 5,868 retained entries, or equivalently every ordered product and every axial entry, hold exactly for one measure. Higher moments of that measure exist simultaneously. There is no approximation of the exponential in this conclusion.

## How the point was found

The [search](../complex39.py) uses a change of coordinates that gives the two linear maps on the orbit matrices orthonormal rows, separately for the two product parities. It alternates projections onto the linear matching equations and onto the positive matrix and scalar cones using Douglas–Rachford iteration. A second pass uses Anderson acceleration. The trial search uses selected linear prices and inequalities. The proof evaluates all 4,213 vertex inequalities and all 23 projected prices afterward. The numerical iteration, convergence criterion and matrix residuals are unnecessary for checking the saved witness.
