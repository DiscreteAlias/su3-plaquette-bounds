# Enforcing the entire one-face program

Both parity blocks of the [degree-18 lift](boundary35.md) can be imposed using only **90 scalar matching equations** and nonnegative weights on a continuous family of columns. Every column represents a whole matrix measure contribution. There is an exact test for a proposed dual price over the continuum, even when the numerical search used only a finite set of columns.

## From all the moments to 90 equations

Use $S_0,S_1,S_2,W$ from the same 1,523 vertex masses and the two basis matrices $P_+,P_-$ of the [boundary calculation](../src/boundary35.py). Apply the congruence $M\mapsto P_\pm^T M P_\pm$ to each measured matrix. The change of basis is invertible, and the cross blocks vanish by simultaneous conjugation. Both blocks must hold at the same vertex masses. The two resulting problems have dimensions $d=5,2$.

Set $\bar c=(u+\ell)/2$, $\delta=(u-\ell)/(u+\ell)$ and $p(z)=P((1+3z)/4)/\bar c$, with the rational endpoints and the degree-18 polynomial from the lift. In particular $p>0$ and $0<\delta<1$. In each block allow atoms $(z_i,v_i)$ with $-1\le z_i\le1$ and $v_i\in\mathbb R^d$, weights $a_i\ge0$ and two unrestricted positive semidefinite matrices $D_+,D_-$. Write $V_i=v_iv_i^T$. Require

$$
 S_j=\sum_i a_i z_i^j V_i\quad (j=0,1,2),\qquad W=D_++D_-,
 \qquad \sum_i a_i p(z_i)V_i=(1+\delta)D_++(1-\delta)D_- .
$$

These are five symmetric equations per block, hence $5(15+3)=90$ scalar equations.

* From the full lift, its [contractive extension proof](boundary35.md) gives a finite positive matrix measure. Split each matrix weight into rank-one terms. If $A$ is the integral of $p$, define $D_+=(A-(1-\delta)W)/(2\delta)$ and $D_-=((1+\delta)W-A)/(2\delta)$. Both are positive semidefinite.
* Conversely, set $S_j=\sum_i a_i z_i^j V_i$ for **all** $3\le j\le18$. The Hankel matrix and the localizing matrix are sums of Gram matrices, the latter with factors $1-z_i^2\ge0$. The equations for $D_\pm$ give the exponential inequalities. This fills all 288 missing real entries at once. There is no rank or nonsingularity assumption on $W$.

The atomic formulation here permits arbitrary supports. Restricting the search to finitely many prescribed atoms can shrink its feasible set. Such a restriction by itself gives no lower certificate for a minimization problem.

## Pricing every atom

For symmetric prices $(Y_0,Y_1,Y_2,C,B)$ in one block require

$$
 F(z)=Y_0+zY_1+z^2Y_2+p(z)B\succeq0\quad(-1\le z\le1),
 \qquad C-(1\pm\delta)B\succeq0 .
$$

Then the linear observable

$$
 \sum_{j=0}^2\operatorname{tr}(Y_jS_j)+\operatorname{tr}(CW)
$$

is nonnegative. Substitute the matching equations to obtain the sum of $a_i v_i^TF(z_i)v_i$ and the two pairings of $C-(1\pm\delta)B$ with $D_\pm$.

These tests characterize the matching problem. To see this, take five slots for the three moments, $W$ and the final equality residual with sign chosen as left minus right. One type of generator is $(V,zV,z^2V,0,p(z)V)$ and the other two are $(0,0,0,V,-(1\pm\delta)V)$. Normalize the generating vectors to unit length. The family is compact and the sum of the traces in the first and fourth slots is one on each generator. Its convex hull is compact and stays away from zero, so its conic hull is closed. Separation of an exterior point $(S_0,S_1,S_2,W,0)$ gives exactly a price of the displayed form.

The [checker](../src/cone36.py) changes $z=2t-1$ and writes all four scalar polynomials in the degree-18 Bernstein basis. For $t^k$ the coefficient at index $i$ is $\binom{i}{k}/\binom{18}{k}$ for $i\ge k$, and zero otherwise, by the binomial theorem. Clear the rational denominators and subdivide at dyadic midpoints. At every terminal interval require all 19 coefficient matrices to be positive semidefinite. Their Bernstein combination is positive semidefinite everywhere on that interval. This sufficient check may be inconclusive on a nonnegative polynomial with exact zeros. Positive pivots use integer Schur complements and a zero pivot requires a zero row.

For a valid price, combine the two blocks by $Y\mapsto P_\pm Y P_\pm^T$ and use the directed intervals for the three character expansions. Select the upper endpoint for a positive multiplier and the lower endpoint for a negative one. Sum the ordered coefficients belonging to each orbit, divide by the orbit size and round upward to an integer. The second axial slot is already conjugated in the ordered lookup. Nonnegative orbit masses preserve validity. Two implementations group the ordered coefficients differently.

## Verifying actual moment extensions

There is also a sufficient positive test that can certify a trial projection without trusting a numerical eigensolver. Set $D_+=D_-=W/2$. For each block form columns $(V,zV,z^2V,p(z)V)$ using rational atoms and upper triangles. The observables $b=(S_0,S_1,S_2,W)$ are enclosed entrywise using the character intervals. A proposed square family of 60 or 12 columns gives a system $A w=b$.

Let $w_0$ be proposed positive weights and $R$ an approximate inverse. Verify with outward integer rounding

$$
 \|I-RA\|_\infty\le\eta<1,\qquad
 \|R(b-Aw_0)\|_\infty\le e<(1-\eta)\min_i(w_0)_i .
$$

The inverse of $RA$ exists by the geometric series. Consequently $w=w_0+(RA)^{-1}R(b-Aw_0)$ has strictly positive entries and solves the matching equations exactly. The checker uses units of $10^{-48}$ for column and observable enclosures. For each rounded column entry it charges one unit of uncertainty. The weight and inverse denominators are carried separately. Thus the proof covers the true, possibly irrational character coefficients.

## The archived input separates the blocks

For the [previous rounded trial](follow35.md) the [60-column certificate](../data/split36.zip) verifies a strictly positive solution in the even block, with all weights above $7\cdot10^{-7}$. The odd block fails already for the quadratic form of $W$ on $(1,4)$. After multiplication by 96 to clear orbit sizes, its integer dot product on the trial in units of $10^{-14}$ is $-32326779910240$ and the largest coefficient magnitude is 1536. The other coordinates cannot repair that violation while the total absolute change in the vertex masses stays at or below 0.00021.

These are statements about the projected data. Even a simultaneous extension of both blocks does not certify feasibility of the entire original linear system or existence of a Wilson measure.
