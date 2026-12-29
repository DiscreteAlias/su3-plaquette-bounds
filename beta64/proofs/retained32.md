# A rotated vacuum weight in the occupied branches

Use the earlier signed swap and slab audits with the conventions of the nonconstant one-path comparison. This uses a single endpoint with the positive fundamental trace as insertion. Fix one exterior event on the parallel links. For $j=0$ the input central label is $\bar 3$ and the branches are $1,8$. For $j=1$ the input central label is $3$ and the branches are $\bar 3,6$. All three other input labels are vacant. Write $X,H$ for the two real transfer amplitudes at this input, $q$ for its mass and $y,z$ for the two exact output masses. Write $A_j,B_j$ for the two upper squared norm constants in swap31.py. We use
$$
 X^2\le A_j q y,\qquad H^2\le B_j q z.
$$
The input matrix $P$ includes arbitrary temporal arms. Let $B$ be the temporal-vacuum slice of its space–time tensor on the spatial arms. As in the one-path comparison, $q=P_{00}$, $B\preceq P$, $B$ is positive semidefinite with nonnegative entries and $\mathbf1^\top B\mathbf1=q$. Denote by $r=e_0^\top B\mathbf1$ the input integral in which just the insertion end has spatial label zero. For $u,d>0$ and $w=\mathbf1-u e_0$,
$$
 u r=q-w^\top B\mathbf1 \ \ge\ (1-d/2)q-\frac{w^\top P w}{2d}.
$$
This uses the weighted square estimate in $B$. Every nonzero temporal label can be grouped together here. The sign of $1-u$ is retained.

## Improved vacuum coefficient

Take a retained kernel support $aX+bH\ge Lq$ from swap31.py with $a\ge0$ and $b>0$. This includes the high kernel by itself. Its lower comparison is valid on each spatial Fourier block by the original slab audit. The vacuum Fourier value can be calculated directly. In the formula for $t v(G)H_S(G)$ in that audit, the integral of $v(G)G$ is $t I$. The resulting partial trace of the coupling projector onto the branch of dimension $d_S$ is $d_S I/3$ by irreducibility. Thus the value at vacuum is exactly $d_S t^2/3$ for each branch. The pairs of values in the two channels are
$$
 (\ell_0,h_0)=(t^2/3,8t^2/3),\qquad
 (\ell_1,h_1)=(t^2,2t^2).
$$
The constant Fourier projector is the kernel taking the value one. Keeping the certified lower price on the other blocks gives
$$
 aX+bH\ge Lq+G r,\qquad 0\le G\le\max(0,a\ell_j+b h_j-L).
$$
Indeed the extra term projects just the one insertion spatial face onto its trivial Fourier mode. The other end remains summed. This explains why $r$ enters linearly. The upward gain also works when the block formula on the retained branch involves a transpose, since the vacuum integral is scalar.

For $v,m>0$ bound
$$
 U=(vq+A_jy/v)/2,\qquad
 H_*= \frac{1}{b}\left[Lq+\frac{G}{u}
 \left((1-d/2)q-\frac{w^\top P w}{2d}\right)-aU\right],
 \qquad Z=\frac{2mH_*-m^2q}{B_j}.
$$
Then $X\le U$, $H\ge H_*$ and $z\ge Z$ by the amplitude estimates. In the mask or histogram tables the two high labels are disjoint in the same merged high output. Its mass covers the sum of both $Z$ values in that event. In the count table each exact branch is separate. For each one, sum its $Z$ values over any subset of the exterior partition at the same count pair. This prices a single translated reduction consistently across that partition. There is no assumption of independence, and no cross term can repair a violated row on these old coordinates.

## An exact test

Use signed histogram pair $(1,1,1,0)$ and $(3,0,0,0)$. The two binary input matrices are positive definite. The sum of the two older local high requirements obtained with the separate low budget $\sqrt{A_j q y}$ is below $0.985$ of the observed merged mass. The new linear estimate demands more than $0.00027849333431$ against less than $0.00025628650374$ available, a factor above $1.08664$. This comparison concerns those older local branchwise requirements only. The short checker quickretain.py verifies all signs and amounts. The code retained32.py uses positive rational support parameters and rounds the final coefficients upward on nonnegative measured masses.
