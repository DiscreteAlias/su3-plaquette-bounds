# Choosing the four-path profiles

Freeze the supplied assignment and consider the [joint insertion comparison](multipath32.md) for every missing bit of a fixed source mask $d$. Its profile $x_i$ vanishes on arm masks that already contain $i$. With one source there is a different output channel for each missing bit. At fixed arm pair the positive output price that minimizes $wB+C/w$ is $\sqrt{C/B}$ when $B,C>0$. For several sources, group the outputs by the actual new parallel mask $d\cup\{i\}$ first, keeping the measured signed exchanges between the competing inputs in $C$. Some additional profiles use the norm cap.

For the initial lower comparison choose $L$ positive definite by a triangular factor times its transpose plus a positive diagonal shift. At fixed $L$ and profile matrix $X$, the maximizing vector $k$ is
$$
 k=\Big[\sum_{s,l}P_{sl}(L+D_{sl})^{-1}\Big]^{-1} X^\top P\mathbf1.
$$
Normalize the sum of squared profile entries to one and search over nonnegative allowed entries and triangular factors. The search values and stationary points play no role in acceptance.

The strongest profiles then use the [full pair exchange](tensor32.md) in place of the initial lower comparison. Search for a skew correction and a common measured price with all 136 order-16 blocks positive, retaining the same output prices. The existing tensor verifier checks all blocks with strict integer pivots. A single-source violation involves no exchange variable and survives arbitrary changes to all hidden transfers while preserving the measured arm marginals.
