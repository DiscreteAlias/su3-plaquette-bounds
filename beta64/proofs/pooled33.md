# Charging merged outputs once

Fix an ordered exterior in the four-class R or J table and a fundamental insertion. For each input $w=(i,h,j,h)$, let $i,j,h$ be either vacant or in $\{+,-\}$ according to three fixed occupancy bits. Use one of the retained comparisons of [the four-edge calculation](layer27.md) for each input separately. Equal legs allow its diagonal comparison. No off-diagonal sign assumption is used.

Before coarsening, a positive insertion maps each low letter to one of the following sets.

| Input | Exact outputs |
|---|---|
| $0$ | $+$ |
| $+$ | $-,6$ |
| $-$ | $0,8$ |

These sets are pairwise disjoint by triality. Thus each exact ordered output word $f$ belongs to at most one input $w$. Coarsening merges $6$ and $8$ into the same high bin. Repeated contributions from different inputs to this bin must fit within its single measured mass.

Choose prices $c_F>0$ for ordered measured outputs. For a retained comparison with weights $v_{wf}$ and lower coefficient $A_w$, put
$$
 H_w=\max_\eta \sum_{f\text{ from }w}
 \frac{t^2 v_{wf}^2\Lambda_w n^2_{wf,\eta}}
 {A_w^2\Lambda_f c_{[f]}} .
$$
The four-edge bound gives $P_w/H_w\le\sum_{f\text{ from }w} c_{[f]}P_f$ on exact labels. Sum over the input list, use disjointness and enlarge to the measured bins to obtain
$$
 \sum_F c_F P_F \;\ge\;\sum_w P_w/H_w .
$$
Here $[f]$ denotes the measured word prior to orbit identification. Ordered outputs with the same orbit remain separate summands. The verifier checks disjointness on exact words, uses the same corner-sector maxima and upper ratio enclosures as the four-edge calculation, and rounds each demand coefficient down before clearing denominators.
