# Adding the two orientations before the population bound

The argument uses the one-end Wilson comparisons of the earlier adjacent-plaquette audit, with unchanged exterior projectors. It applies to the binary occupied/vacant four-wing table for a shared edge $e$. The new step preserves coherence between the two signs.

## The projected vectors

Direct every return path from tail to head of $e$. On each of the three-link paths use the nine normalized matrix coefficients of its fundamental product and the nine conjugates. This gives 18 orthonormal functions by the Haar product isometry. Use the same 18 functions on $e$ itself. Denote by $S_i$ the rank-one projector on the normalized real trace of the single square at $i$, by $B_{ij}$ the corresponding boundary projector on paths $i,j$, and by $D_{ij}$ the normalized sum of the two like-sign product images projected to fundamental or conjugate fundamental at $e$. Here each projector is tensored with identity on every unused link of an output cell. The coefficient spaces sit inside the complete nontrivial path spaces.

For one sign from a vacant source write the projected output vector as $n f_+$ with $f_+$ a unit vector. Its reflected orientation gives $n f_-$ and the two outputs are orthogonal. If the bare demand is $cP$ with source mass $P$ and transfer factor $\rho$, adding the signed-state inequalities gives
$$
 \sqrt2\,cP/(n\rho)
 \ \le\ \operatorname{Re}\operatorname{Tr}\!\left[R\,|(f_++f_-)/\sqrt2\rangle\langle0|\right].
$$
Untouched factors are implicit. Cauchy bounds this by the square root of $P$ times the projected population. Thus the symmetric ray alone costs $2c^2P/(n^2\rho^2)$. Here a single sign is paired with its conjugate at the same exterior. The reflected-kernel proof for the conjugate insertion is valid there. For the boundary the middle link is untouched, even at occupied input.

| Projection | $c$ | $n^2$ | $\rho^2$ | Cost per source |
|---|---:|---:|---:|---:|
| $S_i$ | $3t$ | 1 | $t^{-4}$ | $18t^6$ |
| $B_{ij}$ | $3t^2$ | 1 | $t^{-6}$ | $18t^{10}$ |
| $D_{ij}$ | $3t^2$ | $1/3$ | $t^{-7}$ | $54t^{11}$ |

The last line uses both like-sign products and the complete rank-three antisymmetric isotypic projector. Its normalized image in each sign sector is the product of the two unit alternating tensors on the three endpoint colors. In particular the overall phase of a chosen basis for the central irrep does not change the image. The two-edge trace vectors pair opposite coefficient signs with the same row and column. They have a flat singular spectrum in dimension 18. The three-leg vector uses three identical signs within each summand. Each single leg has reduced density $I_{18}/18$, since each alternating tensor gives $I_3/3$ on one color, and the other two legs distinguish the signs. This calculation refers to the coefficient spaces, with zero on their complements.

For any two pure projections with a common set of legs $C$ and disjoint other legs, their product norm is at most the product of the square roots of the two reduced-density norms on $C$. To see this, contract the two normalized vectors over $C$ between the two inclusion isometries. The remaining matrix is a product of two coefficient matrices, with norm bounded by the product of their largest singular values. Additional identity factors leave that bound unchanged. When the common set in two three-leg projections has two members, the density on that set has the same nonzero eigenvalues as the complementary one-leg density.

Consequently distinct singles, distinct doubles, and a single with a double sharing only $e$ have product norm at most $1/18$. A single with a double containing its path is orthogonal by the coefficient signs. Likewise $D_{ij}$ is orthogonal to $B_{ij}$. Each two of $S_i,S_j,B_{ij}$ overlap by at most $1/18$. These estimates are valid on a common operator with arbitrary other entries and do not assert entrywise positivity for signed transitions.

## Nonnegative prices

For $n$ eligible paths give all singles price $u$ and like-sign doubles price $v$. Stack the inclusion isometries multiplied by the square roots of their prices. The norm of their weighted projector sum equals the norm of the block Gram. Bounding cross entries by their norms and testing on block lengths gives a real symmetric comparison matrix. For $n\ge2$, permutation symmetry gives its largest eigenvalue from
$$
 \frac1{18}\begin{pmatrix}
 u(17+n)&\sqrt{uv}\binom{n-1}{2}\\
 \sqrt{uv}(n-2)&v(17+\binom n2)
 \end{pmatrix}.
$$
Indeed its nonnegative maximal eigenvector can be averaged over permutations without annihilation. For $n=0,1$ the bounds are $0,u$. With $u=v=1$, the bounds at $n=2,3,4$ are $19/18,21/18,(22+\sqrt7)/18$. Each is lower than the corresponding previous separate-sign estimate. For unequal prices the code encloses the upper root by an integer square root and directed ceiling.

For a fixed pair $i,j$ the independent projector $D_{ij}$ can always have price one. Give $S_i,S_j,B_{ij}$ respective prices $w_k$. Their Gram majorant is
$$
 \frac{17}{18}\operatorname{diag}(w_k)+\frac1{18}
 (\sqrt{w_k})_k(\sqrt{w_k})_k^\top.
$$
For $0\le w_k\le1$, its norm is at most one if $\sum_k w_k/(18-17w_k)\le1$. This suffices. The formula also describes the exact Gram test on the 18-dimensional model, since a common uniform spectator vector saturates each pairing. Parameterizing the fractions by $s_k$ gives $w_k=18s_k/(1+17s_k)$. For lower costs $a_k\ge0$ the best weighted sum is
$$
 \frac{18}{17}\left(\sum_{k\in I}a_k-
 \frac{\left(\sum_{k\in I}\sqrt{a_k}\right)^2}{17+|I|}\right)
$$
where $I$ comprises the positive-price terms. Zero costs can be omitted. The active terms satisfy $\sqrt{a_k}>\sum_{j\in I}\sqrt{a_j}/(17+|I|)$. This follows by differentiating the concave function of the $s_k$ on their simplex. For two equal positive demands and a zero third demand each positive price becomes $18/19$.

## Occupancy masks and code

Fix an opposite-crossing target mask $d$, a subset $L$ of the occupied positions in $d$, and a nonnegative vector $x$ on all 16 arm masks. At arm masks $a,b$ the eligible paths are $L\cap a\cap b$. Use the preceding operator bound on that output label cell and multiply by $x_a x_b$. The singles or doubles enter only when the whole selected subset is eligible. For every demand, clear its bits in the three masks on the source side. After summing over $a,b$ for one demand, the two spectator arms have the same restricted vector $x$ on their two sides. The reflection lower bound applies to the resulting quadratic form. The upper Cauchy bound and operator price use the nonnegative combination of physical density operators with those weights. In the fixed-pair test $x$ vanishes unless both selected bits are present. No individual scalar demand at unequal unpaired transverse masks is required.

**symmetric29.py** reconstructs these two types of rows from integer plans. Array entries for each ordered mask divide its orbit mass by the orbit size. All rational charges use lower endpoints before the final coefficient ceilings. Floating searches only select slopes and trial vectors. The rejection of an individual point does not establish an optimum.
