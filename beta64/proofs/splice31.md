# Products with opposite signs and shared exterior labels

Use the hypotheses, orientations and notation in [the two-end audit](leap30.md). This argument adds an explicit opposite-sign product and enforces consistency of each product when the parallel labels are observed in different partitions. Every result is a necessary condition.

## An operator shared by all three descriptions

Fix the ordered square with parallel labels $i,j\in\{0,+,-\}$, both arms initially vacant. For $\sigma=\pm$ let
$$
 V_\sigma=t\sum_f\sqrt{\Lambda_w/\Lambda_f}\ \Pi_f M^\sigma\Pi_w
$$
with the cyclic input $w=(i,0,j,0)$ and the unnormalized fundamental or conjugate trace $M^\sigma$. Let $E$ be an event on the six parallel spectators at the two ends of the square. The real products
$$
 D_{\sigma\tau}(E)=\operatorname{Re}\operatorname{Tr}(\rho E V_\sigma V_\tau^* E)
$$
are additive over any resolution of $E$. This follows directly from cyclicity, idempotence of the spectator projections and commutation with the local operators. With $E$ the pair of near and far vacancy counts $(k,l)$ we can read each $D$ by summing the ordered masks, by summing the signed histograms or by using the two counts directly. The same operator is also a four-link reduction of a seven-link state after tracing its other private path. Reflection interchanges the near and far descriptions with the corresponding relabeling of the ordered source. Translations preserve the trace. No conditional independence is used.

Code 1 uses $D_{++}$, code 3 uses the quadratic form at $(1/2,1/2)$, and code 4 uses $D_{+-}$ itself. For the last one the arm labels in the two output words are always different. In particular a diagonal density on these words gives zero, independent of the sizes of the populations.

## A lower functional on one partition

As in the two-end audit, insert the two operators on opposite ends of the slab, restoring the factor $t$ at each end. The $K$ factor between insertions is the input label $\Lambda_w$. Both outer half factors cancel the denominator in $V$. With the spatial faces at the two ends in opposite orientations this gives
$$
 D_{\sigma\tau}=\sum_{s,l} d_s^\sigma d_l^\tau A_{00;sl}.
$$
One may also polarize the three identities for plus, minus and their mean. The tensor is symmetric in $s,l$ and the entries $A_{00;sl}$ are nonnegative. Here the indices denote the exact labels before binning. In the four bins $0,+,-,H$ put $\theta=3t_0^2$ and $g=3t'_0$ with the inherited lower endpoints. Use the positive and negative directed gaps
$$
 p=(0,0.15344,0.21632,0.31050),\qquad
 q=(0,0.21632,0.15344,0.31050)
$$
and $v=(0,1,1,1.9)$. The one-sign ratios exceed $\theta+p_s,\theta+q_s$, respectively, and the mean exceeds $\theta+g v_s$. These are the earlier spectral estimates. For the mixed product the symmetrized coefficient is at least
$$
 \theta^2+\theta g(v_s+v_l)+(p_s q_l+p_l q_s)/2.
$$
Indeed expand around $\theta$, apply the mean bound to the linear terms and the separate directed bounds to the two nonnegative products. Thus for code 4 use
$$
 f_{sl}=(v_s+v_l)/2+(p_s q_l+p_l q_s)/(4\theta g).
$$
The computation rounds $f$ down on the $10^{-10}$ grid. The original single-sign and mean formulas apply to codes 1 and 3. For each conditional event check the ten rational matrices $f_{sl}e_0e_0^\top-Z+K_{sl}$ by fraction-free leading minors. Here $K$ is symmetric inside each pair and skew under pair exchange. As before its contribution vanishes, so
$$
 D\ge \theta^2 P_{00}+2\theta g\langle Z,P\rangle .
$$
An empty code just uses $D\ge\theta^2P_{00}$. Both terms use the coefficients fixed before the lower support was computed.

## An upper functional on another partition

For the measured output probabilities $p_F$, any positive output weights $c_F$ give
$$
 D_{\sigma\sigma}\le U_\sigma=
 \left(\sum_F W_{\sigma F}/c_F\right)\left(\sum_F c_F p_F\right).
$$
This is the prior single-source transfer norm with the same coarse label convention. For the mean use its disjoint signs with squared factors $1/4$. For the actual cross and an independently selected positive rational $r$ per event the Gram inequality gives
$$
 D_{+-}\le (rU_++U_-/r)/2 .
$$
Sum the lower expression in one partition of the counts and the upper in a different one. They bound a single number. Subtraction eliminates that number without identifying any unequal conditioned probabilities. The code uses the exact rational weights, checks both partitions are complete and rounds the resulting coefficients up on nonnegative columns.
