# Pooling mixed arm comparisons

Use the same fixed positive insertion, ordered exterior and disjoint output sets as in [the diagonal pooling argument](pooled33.md). A word now has the form $w=(i,a,j,b)$, where $a,b$ run over $\{+,-\}$ or $\{0,+,-\}$ independently. Retain one fixed crossing comparison for each ordered pair $(i,j)$. Use the same comparison for every arm pair at those marks.

With [the four-edge notation](layer27.md), let $D_w=\sum_f v_{wf}D_{wf}/A_w$. Let $X$ be any real Gram matrix on the arm letters at those marks. The lower comparison applied to each generating vector and summed gives
$$
 \sum_{a,b} X_{ab}P_w \le \sum_{a,b} X_{ab}D_w .
$$
The upper comparison bounds $|D_w|$ by $\sqrt{P_w H_w\sum_{f\text{ from } w} c_{[f]}P_f}$ via the very same Hilbert–Schmidt estimate. Hence
$$
 2X_{ab}D_w \le X_{ab}^2H_w P_w + \sum_{f\text{ from } w} c_{[f]}P_f .
$$
This allows either sign of a Gram entry. Sum over ordered arm pairs and marks, using a separate $X^{ij}$ at each pair of marks. Triality gives disjoint exact output words across every distinct low input, so
$$
 \sum_F c_F P_F \ge \sum_{i,j,a,b}
 (2X^{ij}_{ab}-(X^{ij}_{ab})^2 H_w)P_w.
$$
The verifier constructs each Gram matrix as a sum of squares of rational vectors. The upper enclosure of $H_w$ is multiplied by a nonpositive coefficient before the demand is rounded down. When only two arm letters are used the third component of each vector is zero.
