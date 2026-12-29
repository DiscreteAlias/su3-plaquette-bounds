# Shared real exchanges and a lower bound on them

All statements use the inherited normalized isotropic Wilson slab on the even periodic hypercube, $L\ge4$. See [the Gram proof](path31.md), [the Clebsch contraction](crossgeo31.md), [the two-slice symmetry](leap30.md) and [the slab audit](slab.md). We assume these reductions. The integer replay checks the implications for the stated relaxation.

## Which coordinates are shared

Fix the central oriented spatial edge $e$ and two different private paths $i,j$. Both run from the tail to the head of $e$. The other two wings have opposite occupancy mask $d$ and arm masks $a,b$ with bits $i,j$ omitted. At the parallel links opposite $i,j$ specify remote events $u,v$ on the other three parallel neighbors of each. For the fundamental pair these are ordered binary occupancies. For the higher representations we keep only the two vacancy counts.

Let $S^r_{ij}$ transport the normalized open-path basis on path $i$ to the identical basis on path $j$, leaving $e$ and the vacated path in the vacuum. Its source has $e$ and $j$ vacant. Include the conjugate whenever distinct. For the real unit trace creation maps, on these five active objects (the edge, two paths and two spectator events),
$$
 S^r_{ij}=N_r B_{ir}^* B_{jr},\qquad N_r=18,72,64
$$
for the fundamental, sextet and adjoint families. This follows by contracting the shared edge in the Schmidt expansions. Write $E$ for the specified spectator projection and take
$$
 z_{ij,r}(d,a,b,u,v)=\operatorname{Re}\operatorname{Tr}(\rho E S^r_{ij} E).
$$
Here $\rho$ is the one normalized slab state, with identity extensions understood. The projected density is subnormalized. Partial trace to the two squares, to the first translated exterior or to the second translated exterior gives the very same entries after the omitted masks have been summed. For example the first exterior sees $\sum_v z_{abuv}$, the second $\sum_u z_{abuv}$ and the ordinary exchange sees $\sum_{uv}z_{abuv}$. This is linearity of partial trace and completeness of disjoint projectors. It is valid for the off-diagonal because those projectors commute with the transport.

The common edge can be translated to the origin, and its direction fixed by a lattice isometry. The four available directions then have cyclic order. Transverse rotations and reflections act by the eight dihedral permutations. A reflection reverses the three remote bits in each ordered mask. In particular the remote order at $i$ is the two transverse side directions with the continuation of $i$ in the middle. For a bent pair, the corner $i+j$ occurs in both remote masks and the two bits there must match. For straight pairs at side four the two forward links also coincide. We allow both values independently in this last case for a uniform relaxation, with the physical extension assigning zero to impossible pairs. At larger even sizes those links need not coincide. The other remote links are disjoint from the central five parallel links. Axial reflection interchanges $a,b$ and preserves the real, conjugation-summed entry. Taking the adjoint interchanges $(i,u)$ and $(j,v)$. These operations explain every orbit identification in the calculation. A different pair of plaquettes that merely intersects the first pair is not identified with it. The comparison uses only equal operators or the specified marginal sums.

The result is 2,592 real cells. Each diagonal in the arms needs one nonnegative column. An off-diagonal uses a difference of two nonnegative columns. The sum of those columns bounds its absolute value and can be chosen equal to it. The model uses 4,128 new columns. Every original scalar column is retained. This is a real compression of the signed problem. It does not keep every color component, every imaginary part or all remote labels on higher representations.

## The inequalities on those columns

At fixed $u,v$ the axial phase argument in the [Gram proof](path31.md) still applies. The extra factors are character kernels on parallel crossings, with sums over the specified labels. Duplicated physical links have a single projector. Thus $z_{aa uv}\ge0$ and the $a,b$ matrix is positive semidefinite. The model tests the diagonals and the directions $e_a\pm e_b$ on the remote sum. It uses the same signed columns in all selected Gram inequalities. In the notation of that proof the term in the row for a fixed pair and channel is
$$
 2h_r^2\sum_{a,b,u,v}\frac{\theta_{ab}}{N_r}\, z_{ij,r}(d,a,b,u,v).
$$
In that formula the arm masks in $\theta$ include the two active paths. The stored exchange indices remove them.

Let $q_i,q_j$ denote the corresponding word populations with one private path occupied and the other vacant. Then $|z|\le\sqrt{q_iq_j}$. For the same $a,b$ the distinct representation families have disjoint private words. Summing over representations and remote labels bounds $2\sum|z|$ by the sum of the two corresponding near wing masses. Summing over both arm labels instead, each of the two full word masses is bounded by the measured one-sided probability at the relevant vacancy count. At fixed $u$ on the first side we have
$$
 2\sum_{a,b,v}|z_{abuv}|\le g M_i(u)+V_i(u)/g\qquad(g>0),
$$
and likewise at $v$ on the second side, with $M,V$ as in the Gram proof. The joint prices on both translated masks there also bound the absolute sum. The code uses all these estimates on the same unknowns. A dual check requires the residual of each added column to be nonpositive. They cannot be paid by an unverified tolerance.

## Why the fundamental exchanges cannot all vanish

Here is the new lower comparison in the file force31.py. Keep $d$ fixed. Require the opposite links of $i,j$ to be vacant. Take the input on $e$ in either fundamental sign. The two active paths have vacuum temporal arm labels in the input used to compare with the exchange. All arms outside these two paths are summed.

Write $P$ for the two by two matrix of input masses with the two right temporal arm labels grouped as both vacant (0) or any other pair (1), and the same grouping on the left. Explicitly
$$
 P_{kl}=\sum_{\mathbf1_{a\cap\{i,j\}\ne\emptyset}=k,\ \mathbf1_{b\cap\{i,j\}\ne\emptyset}=l} W_1(d,a,b).
$$
Here and below mask intersections mean intersections of sets of occupied directions. In this display $a,b$ run through full masks.

Introduce $A_{kl;mn}$ by expanding also the spatial faces at the two ends for the two chosen paths, grouping them in the same way. At a fixed pair of spatial labels the usual axial reflection makes the matrix on the two temporal halves positive semidefinite. The two spatial squares in one time slice give a product of positive character kernels. This works also for a bent pair because the two transverse links are distinct at each end. The selected parallel labels remain on crossings. Interchanging the $x$ and time axes interchanges the two pairs of labels up to reflections and conjugation. The two fundamental signs are summed and all other marks are binary. This proves $A_{kl;mn}=A_{mn;kl}$, using the same argument as the one-square two-slice comparison. Consequently
$$
 B_{mn}=A_{00;mn}=A_{mn;00},\qquad
 0\preceq B\preceq P,\quad B_{mn}\ge0,\quad
 \mathbf1^\top B\mathbf1=P_{00}.
$$

For clarity, the actual operator in this step is the private path transport, with **vacuum on the central edge in its source and image**. The probability used to compare to it has the fundamental on that edge. At a fixed sign let $r$ be the transported representation. In the notation of the coupled-path proof the central output is $S=1$, the path representation is $r$ and the coupling input is $A=r$. The endpoint map is $D_r(G^{-1})$ and has transposed kernel $\overline{D_r(G)}$ in the reflected indices. The second end uses its conjugate. The ratio of the scalar weights for transport and reference is $d_r t^3/(d_r t)=t^2$. Each modified spatial kernel has the lower comparison
$$
 v(G)\overline{D_r(G)}\succeq t I.
$$
Indeed the matrix kernel is positive definite, by the product of the Wilson kernel and the unitary representation kernel. Its constant Fourier block is exactly $t I$ by Schur orthogonality. Subtracting that block leaves the other positive blocks. At the other end conjugate the formula. The two factors act on separate endpoint indices. This is why the tensor product comparison applies even when the two paths have different directions. The unmodified spatial face of the pair at each end has $v\succeq1$. Replacing the four spatial factors by their constant blocks costs a further $t^2$. The remaining integral is precisely the all-vacuum arm event in $B_{00}$. Restoring the two signs gives
$$
 Z_{ij}(d):=\sum_{a,b,u,v} z_{ij,3}(d,a,b,u,v)\ \ge\ t^4 B_{00}.
$$
The subscript 3 here refers to the physical fundamental representation, coded 1. The masks in $Z$ omit the two active bits. No orientation-independent lower eigenvalue of a nonconstant retained Fourier block is assumed.

For any positive $u,b$ put $w=\mathbf1-u e_0$. Applying the weighted square inequality to $B^{1/2}\mathbf1$ gives
$$
 P_{00}\le (1+1/b)u^2 B_{00}+(1+b)w^\top P w.
$$
The code combines the two inequalities at rational prices. It first replaces $t^4$ by a rational lower endpoint against the nonnegative $B_{00}$. This remains valid when the resulting linear lower estimate for $B_{00}$ is negative. The frozen list contains 132 rows.

## The larger arm matrices

The same axial reflection with no active insertion gives $[W_f(d,a,b)]_{a,b=0}^{15}\succeq0$ for each central class $f$ and opposite mask $d$. Sum over exact crossing labels with their positive coefficients and apply the same real test vector on the two halves. All 16 arm masks are allowed. The six dihedral classes of $d$ give 18 matrices. Each of the 150 explicit supports has an integer test vector. An example can be checked on the whole matrix using strict positive definiteness of the rational entries after multiplying out the orbit denominators. A positive matrix on this list is still only a necessary condition for a joint physical state.
