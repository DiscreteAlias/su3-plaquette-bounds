# Simultaneous real trace tests on all six cube faces

Use the state, bit order and constant $c$ of the [conditional cube comparison](cube34.md). Each active face $F$ has a normalized real trace ray, independent of starting corner and direction, with orthogonal projector $P_F$ tensored by identity on the other eight links. Let $R_w$ be the common twelve-link density compressed to a binary word $w$, with trace $p(w)$. Whenever all four bits of $F$ are one, its conditional ray population on that spectator event is exactly $\operatorname{Tr}(R_wP_F)$. Each term of the trace vector belongs to that binary support, so the compression on the active edges does not change this population.

## From both reflection directions to six populations

Choose three positive semidefinite matrices $H_d$ on eight half labels, recorded as sums of outer products of integer profiles. Here $d$ counts occupied spectator crossings, so both orders of a mixed pair use $H_1$. In the notation of the conditional cube comparison, the half indices are $(w_5,w_8,w_9)$ and $(w_7,w_{10},w_{11})$. If $(w_1,w_3)=(0,1)$ interchange the last two bits in both indices. This permutation preserves positivity at the fixed crossing event.

Apply the conditional insertion **before** the entrywise upper estimate, in all 48 frames obtained by permuting and reversing the axes. Each face occurs eight times, including both choices of axial reflection. For a word in a given frame, add $H_d(a,b)$ to $V(w)$ when the active bits are all zero. Add the same entry to $b_F(w)$ when the active bits are all one. Otherwise there is no contribution in that frame. Summing the insertion inequalities gives

$$
 c\sum_w V(w)p(w)
 \le \sum_w\sum_F b_F(w)\operatorname{Tr}(R_wP_F).
$$

The coefficients for each population are combined before taking the positive part $h_F=\max(0,b_F)$. A rotation or reflection of a word just permutes the six accumulated face coefficients. The final scalar coefficient is therefore constant on a cube orbit.

## Paying for all six faces in one output

For two incident faces, $\|P_F P_J\|\le1/18$. Indeed the normalized sum of the two fundamental trace vectors of opposite sign has eighteen equal Schmidt coefficients $1/\sqrt{18}$ across the common edge versus the other three edges of a face. This follows from Peter–Weyl orthogonality of the matrix entries on the common edge and on the product of the other three. Contracting the common edge between the two real trace isometries yields $1/18$ times an isometry on those eighteen modes, extended by zero on the complement and tensored with the unchanged factors. Opposite faces use disjoint edges and the bound one suffices.

At a fixed word, put $s_i=h_{i,0}+h_{i,1}$ for the two faces normal to axis $i$. The norm of $\sum_F h_F P_F$ is bounded by the largest eigenvalue of

$$
 B_{ii}=s_i,\qquad B_{ij}=\sqrt{s_i s_j}/18\quad(i\ne j).
$$

To see this, take the Gram matrix of the six range inclusions scaled by $\sqrt{h_F}$. In the space of each face replace its vector by its norm and apply the two overlap bounds to all cross terms. For each pair of opposite faces the resulting scalar sum of norms weighted by $\sqrt{h_F}$ is at most $\sqrt{s_i}$ times the Euclidean norm of that pair. These three norms have the same total squared norm as the original six vectors. This proves the comparison even for zero weights.

The code takes the smallest integer $u$ with $uI-B\succeq0$. The sum of the three $s_i$ is an upper bound by the trace. Binary search checks all principal minors. With $(s_1,s_2,s_3)=(r,s,t)$ and $(a,b,d)=(u-r,u-s,u-t)$ the order-three condition is
$$
 5832 abd\ge18(ast+brt+drs)+2rst.
$$
All tests use integers. The resulting necessary inequality is $\sum_w[u(w)-cV(w)]p(w)\ge0$. It charges the six faces to a common state while leaving every cube probability free. This is a necessary projection of the twelve-link state. A passing test supplies no extension theorem.

## A local strictness witness

Let each binary edge be independently occupied with probability $5/13$. Every reflection matrix in test G is a nonnegative rank-one outer product. With the notations of test Y,
$$
 p^1=(5/8)^4 p^0,\qquad (5/8)^4>c.
$$
The matrix $p^0$ is positive semidefinite. Hence $p^1-cp^0\succeq0$ and using positive parts on the occupied side preserves each inequality. This proves all individual G and Y profiles, including profiles absent from the finite lists.

The single constant profile $v=(1,1,1,1,1,1,1,1)$ for each $d$ violates the simultaneous test. In primitive row scaling its dot product with the 144 integer orbit numerators over $13^{12}$ is $-119509035380467984474865664$. The function `strictness` recomputes the sign directly. This product example compares the local cube tests only. No feasibility for the rest of the finite program is asserted.
