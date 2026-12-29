# Conditional Gram prices on four arms

Use the [four-path slab](tensor32.md) and [translated labels](translated32.md) with central class $f$ and opposite mask $d$. Let $W_{ab}$ be the measured ordered-arm probability, with $0\le a,b<16$. Label the four transverse directions cyclically by $j=0,1,2,3$ and use $t_j=a_j+2b_j$. The ordered exterior triple at $j$ is $(\gamma_j,\eta_j,\gamma_{j-1})$, where $\gamma$ records the four shared corners and $\eta_j$ records occupancy on the parallel link at twice the transverse displacement.

The first tests condition on $h=\gamma$. The forward tests choose a path $k$ and condition on $h=\gamma+16\eta_k$, using masks as integers. This uses only one additional remote parallel event, so a possible identification of two forward links at side length four leaves the argument unchanged. The slab hypothesis allows any specified remote parallel labels. Thus $W^h$ is entrywise nonnegative and positive semidefinite in $a,b$, and $\sum_h W^h=W$. The tables need no division by the event mass.

Set $q_j=\gamma_j+2\gamma_{j-1}$ and $r_j=j$ except that $r_k=4$ when the forward test retains $\eta_k=1$. The measured $R$ table gives the joint sums $R_{rtq}$ over $r_j=r,t_j=t,q_j=q$. Construct these sums directly with the ordered exterior labels, including their original multiplicities. Choose signed integer prices $c_{rtq}$ and at most sixteen integer vectors $v_{hm}$ of length sixteen per mask. Define
$$
 H_{ab}=\max_h\left(\sum_j c_{r_j t_j q_j}+\sum_m v_{hm}(a)v_{hm}(b)\right).
$$
Then
$$
 \sum_{a,b}H_{ab}W_{ab}-\sum_{r,t,q}c_{rtq}R_{rtq}
 \ \ge\ \sum_{h,m} v_{hm}^{\mathsf T}W^h v_{hm}\ \ge\ 0.
$$
The first inequality uses the maximum on each nonnegative joint cell. The second uses conditional reflection positivity. Any strict violation rules out every completion with those measured marginals. These tests place no restrictions on which signed insertion prices can readjust.

For discovery, project two copies of the unknown block array onto agreement and the measured affine marginals, then project the reflected copies onto the PSD cone and the nonnegative orthant separately. A Douglas–Rachford iteration yields trial marginal prices and negative eigendirections. Rounding the prices and vector factors to integers only picks a test. The proof recomputes the maximum over all sixteen or thirty-two masks and the entire pairing using integers and exact fractions. No separation margin, eigenspace accuracy or convergence claim from the numerical search is assumed.
