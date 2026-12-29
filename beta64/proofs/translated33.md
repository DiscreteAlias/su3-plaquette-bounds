# Repricing the straight pair

Use the [real transfer representation](live31.md), including the choice of the positive and negative exchange columns whose sum is the absolute value on a physical extension. Fix fundamental paths 1 and 4 opposite each other, parallel spectator mask 2, and the first path's remote triple at index 4 in the ordered binary list. For every consistent opposite triple and every ordered pair of remaining temporal arm masks, the partial isometry estimate gives
$$
 |z_{abuv}|\le\sqrt{q^i_{abuv}q^j_{abuv}}.
$$
Write $M_i(u)$ for the summed fundamental word mass on the first translated square and $V_i(u)$ for its vacant word mass with the second path occupied. These are exactly the two entries returned by [outside](../src/pathrp31.py) on side zero. They dominate the respective sums of $q^i$ and $q^j$ by disjointness and omission of unmeasured labels. For any $g>0$ Young's inequality and summation give
$$
 g^2 M_i(u)+V_i(u) -2g\sum_{a,b,v}|z_{abuv}| \ge 0.
$$
The selected price $g=96390172/10^8$ replaces the coarser grid of the original translated test. Multiplying by $10^{16}$ makes the coefficients integral. Summation includes both ordered arm orientations and orbit multiplicities. This tests the supplied exchange entries. It does not alone rule out changing those entries at fixed scalar marginals.
