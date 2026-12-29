# Translated labels and the common exchange matrices

Assume the geometry and normalization in [the tensor argument](tensor32.md). All indices in the following calculations refer to one marked edge and its translates and reflections. Probabilities are not renormalized after conditioning.

## The four shared corners

Number the paths cyclically by $k=0,1,2,3$, so the bit for $k$ is $2^k$. The allowed transverse displacements $p_k$ from the center are the positive first, positive second, negative first and negative second directions. Write $\gamma_k$ for occupancy on the parallel edge at $p_k+p_{k+1}$. At the neighbor $p_k$ the exterior triple, excluding the center, is
$$
 u_k=(\gamma_k,\ \text{occupancy at }2p_k,\ \gamma_{k-1}).
$$
This agrees with the near order $(k+1,k+2,k-1)$ of the other central neighbors. Joint reversal of both triples is a reflection. At side four some forward edges coincide. We can drop this additional restriction in a uniform necessary condition. The four corners themselves stay distinct.

Use $W^\gamma_{ab}$ for the arm probabilities at fixed central class and opposite mask, now specifying all four corners. These are the spatial sums of the blocks $A^\gamma$ of the common array. Hence they are nonnegative, symmetric and positive semidefinite in $a,b$. They sum to $W$. The marginal of arm bits $(a_k,b_k)$ and the two corners incident on $k$ is determined by the inherited $R$ table. Sum the two central fundamental signs for class 1, select the higher bin for class 2, sum the exact opposite and arm labels giving the required bits, and sum the forward bit. The input alphabet of $R$ consists of vacuum, the two fundamental signs and the remaining representations. These prescriptions apply before orbit identification.

For the event $f=2,d=5$, the probability of $\gamma_0=1$ under the incoming data is $0.0008431131069467679$ using the first path and $0.0001063482874268409$ using the second. This already rules out any joint array. The corner32 module enforces both directions of the equality for every inequivalent such choice. Eighteen identities are recorded, of which twelve fail at the incoming point. Some identities are linearly dependent.

More generally write $p_k(a_k,b_k,\gamma_k,\gamma_{k-1})$ for arbitrary prices and $R_k$ for those measured marginals. For each full corner mask one may include nonnegative multiples of arm squares $v_\gamma v_\gamma^\top$. Denote their sum by $G_\gamma$. The outer32 tests impose
$$
 \sum_k \langle p_k,R_k\rangle \le
 \sum_{a,b} W_{ab} \max_\gamma
 \left[\sum_k p_k(a_k,b_k,\gamma_k,\gamma_{k-1})+G_\gamma(a,b)\right].
$$
The included squares have nonnegative total against $W^\gamma$. Maximizing at each ordered arm pair only enlarges the right side. The computation uses all sixteen corner masks in that maximum. The initial lists come from three different searches, so the lists may share prices.

## Conditional two-arm square

For adjacent $i,j$ condition on their shared corner $g$ and sum the other corners. Write $P^g$ for this partial arm matrix. Let $e$ be the ones vector and $r_i(a)$ the indicator that arm mask $a$ contains bit $i$. For $\epsilon=\pm 1$, any $h_g>0$ and any real $m_g$, sum the two nonnegative forms
$$
 \frac{1}{h_g}(h_g r_i+\epsilon r_j-m_g e)^\top
 P^g(h_g r_i+\epsilon r_j-m_g e).
$$
The only term using both arm bits has coefficient $2\epsilon$ independent of $g$, so it uses the measured $W$. All other terms are read from the two incident $R$ marginals. Either side has the same total by the corner identity. In junction32.py the total is read on the first path. The 29 saved rows use rational parameters. Seven target the first replacement and 22 target the incoming point.

## A corner-dependent price for the actual transfers

A full spatial price $Y$ from tensor32 is valid separately at each fixed corner mask. For a set of active pairs, keep the intersection of their observable corner sets. Each pair observes the union of the corners incident to its two paths. Let $m$ denote the intersection and $c=\gamma\cap m$. Choose $0\le\lambda_c\le1$. Then $c$ can be computed from the two translated triples of **every** active pair in that group. The same weight must multiply the demand and the transfer.

Write $Z_c$ for the sum of the actual signed transfer contractions, including the tested arm profiles, in that class. Absorb the nonnegative Fourier and grid factors into $Y$. The linked32 rows follow from
$$
 \sum_c\lambda_c Z_c \ \ge\
 \sum_k\langle p_k,R_k\rangle+
 \sum_{a,b}W_{ab}\min_\gamma
 \left[\lambda_{\gamma\cap m}Y_{ab}
       -\sum_k p_k(a_k,b_k,\gamma_k,\gamma_{k-1})\right].
$$
To prove this, sum the conditional tensor estimates with their corresponding weights. Subtract the marginals on the right and bound the coefficient of each nonnegative $W^\gamma_{ab}$ by the minimum over corner masks. The min is evaluated with integers. These 22 rows constrain the individual exterior entries of the exchange. No optimization is used to check the min.

## One Gram matrix for every path at a fixed parallel mask

For each conjugate family $r$, opposite mask $d$ and missing path $i$, let $V_{i,u}$ erase the normalized open-path representation on $i$ into the vacancy, carrying its orthonormal basis index into a common auxiliary space. The central edge is vacant. Fix the remote event $u$ at $i$, the prescribed parallel labels on the other paths, and leave their arm labels free. The output has parallel mask $d$. Choose the same open-path orientation on all paths, with distinct conjugate signs in disjoint auxiliary spaces. The vectors $V_{i,u}\rho^{1/2}$ in the Hilbert space of operators have a positive Gram matrix.

The diagonal squared norm is at most the measured probability of the corresponding three occupied labels with the central edge vacant and the specified exterior. For the fundamental this is the sum of the two $R$ words. The higher channels use the seven-label vacancy counts and a sum over the required signs. A count can include other masks and only increases the diagonal. Opposite exterior events at the same $i$ are orthogonal. For $i\ne j$ the contraction $V_{i,u}^*V_{j,v}$ transports the normalized basis on $j$ to $i$. The vacant outgoing paths force the untouched path on each input to be vacant. All common spectator arms can be summed, with the incompatible exterior pairs omitted. The real entries are exactly the signed sums in erase32.py. Enlarging diagonals by the nonnegative differences from their stated caps preserves positivity.

There are four opposite-mask classes admitting two or more missing paths, and three representation families. The largest of the twelve real matrices has order 32. At the two control assignments, slice32.py checks all twelve with integer leading pivots or the diagonal criterion. Separately, at each fixed compatible remote pair the axial reflection of [the previous path argument](path31.md) supplies positive arm matrices of order four. The checker reduces these to 288 inequivalent matrices by simultaneous row and column permutation. For the repaired controls they are diagonal and nonnegative. Only the explicitly saved directions contribute to a lower certificate.

These matrices are necessary compressions. They do not fill in the unmeasured representation indices or furnish a sufficient test for a global physical state.

## Exact probability completion without conditional matrix positivity

The example called outer32 passes the 131,138 inequalities. Its binary extension is checked against its own measured data. Here and in cornerlaw32.py we sum out the forward bit of each exterior triple, the individual nonvacuum representations and the open indices.

Fix $(f,d)$ and write $T_k=a_k+b_k$ for the ordinary sum of the two arm bits. Group $W$ by the 81 vectors $T$ and denote the grouped mass by $w(T)$. For each $k$ keep the measured joint distribution of $T_k$ and the two incident corner bits. The file stores a nonnegative table $Q(T,\gamma)$ on $81\cdot16$ possibilities. The exact equalities checked are
$$
 \sum_\gamma Q(T,\gamma)=w(T),\qquad
 \sum_{T,\gamma\text{ matching }(r,p,q)} Q(T,\gamma)
 =\Pr(T_k=r,\gamma_k=p,\gamma_{k-1}=q,f,d)
$$
where the matching on the left uses the indicated path $k$. These are 81 plus 48 equalities per block, with redundancies. The integer scale for the stored entries is 16 times the normalization column of the assignment times the denominator listed for the block.

For each ordered $(a,b)$ with sum vector $T$, take
$$
 W^\gamma_{ab}=W_{ab}\,Q(T,\gamma)/w(T)
$$
when $w(T)>0$ and zero otherwise. These arrays have the required ordered marginal. At a path with $T_k=1$ the two orientations are equiprobable for each $T$ by $W_{ab}=W_{ba}$. The measured incident marginal has the same symmetry. Both equalities are checked explicitly. Thus the disaggregation also matches each ordered incident marginal, including the two mixed orientations separately. Average over the stabilizer of $d$ and transport the representative to all its images if an equivariant family is desired.

The table in outerlaw32.json has 2,034 positive entries in 18 representative blocks. It suffices for the indicated binary probabilities. The two additional inequalities from beyondpsd32.json rule out every completion with conditional matrix positivity at these same marginals. See [mask 1](../separators/mask1.tsv) and [mask 5](../separators/mask5.tsv).
