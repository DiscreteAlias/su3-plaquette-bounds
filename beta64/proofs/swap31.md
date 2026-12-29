# Measuring a signed path exchange through three spectator partitions

Assume the inherited slab and fixed-crossing Fourier comparisons at $\beta=32/5$ with even side at least four. The calculations below use the common physical density and remove unobserved matrix entries by linear bounds. They do not prove sufficiency of the resulting conditions.

## The matrix element and the factor 18

Use cyclic square order $(e,a,c,b)$, so its trace is $\chi(eW)$ with $W=acb$. The common link $e$ is directed forward. Its alternative three-link path $j$ in the same direction has holonomy $U_j=W^{-1}$. For a fixed spectator event, let $\rho$ be the unnormalized conditional state on these four links. Denote its one-end transfer amplitudes by $\operatorname{Re}\operatorname{Tr}(\rho V)$. The maps $V$ use the convention $t\sqrt{\Lambda_{\rm in}/\Lambda_{\rm out}}$ times projected multiplication by the positive fundamental trace.

Take the input with $e$ in $\bar3$ and all three path links vacant. The output retaining $e$ in the vacuum has all path labels positive in cyclic convention. Haar integration gives
$$
 \int \sqrt3\,\overline{e_{uv}}\,\operatorname{Tr}(eW)\,de
   =\frac{\sqrt3}3 W_{vu}
   =\frac{\sqrt3}3\overline{(U_j)_{uv}}.
$$
The transfer factor is $t\sqrt{t/t^3}=1$. Thus this retained amplitude $X_0$ is $1/3$ of the real expectation of the signed partial isometry $S_{e\to j}^{-}$ that moves a negative fundamental basis vector from $e$ to $j$ and leaves $e$ vacant. Conjugation gives $S^+$. The coefficient is positive.

This also identifies a genuine off-diagonal in the three-path Gram calculation. Orient all paths $e,i,j$ in the same direction. Write $|\ell\rangle$ for the 18 normalized open-path matrix elements for both fundamental signs, $|\bar\ell\rangle$ for the conjugate element, and $o$ for the path vacuum. Use the unit real trace creation map
$$
 B_{ri}=18^{-1/2}\sum_\ell |\ell\rangle_r|\bar\ell\rangle_i
      \langle o|_r\langle o|_i
$$
with identities on unused factors. The ordered paths share endpoints and have disjoint link sets. Contracting their common path gives the operator identity
$$
 B_{ei}^* B_{ij}
   =\frac{\Pi_{i,0}}{18}(S_{e\to j}^-+S_{e\to j}^+).
$$
The right input sign projection selects one term. With $i$ vacant its signed real expectation is therefore $X_0/6$. Summing over signs recovers the real-trace exchange. More generally with any spectator projectors on disjoint links the equality persists under conditioning. Without the vacuum condition on $i$, $X_0$ includes the complementary spectator events as well. The rows below use sums of actual amplitudes over exterior partitions. They do not isolate every conditional term on the seven links.

## Signed amplitudes in the same exterior event

Fix any event $D$ on the two triples of remaining parallel links, drawn from the ordered bits R, the signed histograms J, or the vacancy counts in the table named seven. These labels concern parallel crossings, so the axial comparison applies for each event. At $e$ use input $\bar3$ for channel $j=0$ and $3$ for $j=1$. In either case the other three square links are vacant. Denote the corresponding mass by $p_j$. Let $X_j,H_j$ be the real transferred amplitudes of the two exact output branches. The output has $a,c,b$ all positive and the following labels on $e$.

| Channel | Low branch and mass $y_j$ | High branch and mass $z_j$ | Upper squared norms $A_j,B_j$ |
|---|---|---|---|
| 0 | vacuum | $8$ | $1/9,\ 8/(9\lambda_8)$ |
| 1 | $\bar3$ | $6$ | $1/(3t),\ 2/(3\lambda_6)$ |

The bare projection to $R$ has squared norm $d_R/9$ by integrating the vacant open path and taking the partial trace of the coupling projector. Its squared transfer factor is $1/\lambda_R$. Trace Cauchy and the inherited retained supports give
$$
 X_j^2\le A_j p_j y_j,\qquad
 H_j^2\le B_j p_j z_j,\qquad
 H_j\ge h_j p_j,\qquad
 X_j+\gamma H_j\ge Lp_j.
$$
Here $h=(8\lambda_8/3,2\lambda_6)$. The last comparisons use $(L,\gamma)=(3t^2,1)$ or $(a/(1+b),b/(1+b))$ for each corresponding retained low row in `rows26.LOW`. This is the prior inequality for the low branch plus $b$ times the total. Only its axial application at vacant arms is required. All amplitudes have one orientation across the tests. Switching the retained crossing from $c$ to $e$ is by the reflected and charge-conjugated version, with the same cyclic conventions. In R and J the displayed high column $Y$ is a merged label, so
$$
 z_0+z_1\le Y.
$$
Indeed the two exact occupied labels $8$ and $6$ differ on $e$. No other sector is subtracted. In the count table the two high columns are exact.

Fix ordered vacancy counts $(k,l)$. For a given channel and amplitude, summing it over every R pair at those counts, every J pair at those counts, or the one count event gives exactly the same real number. This follows by orthogonal resolution of the exterior projectors and partial trace. Equivalently, take the common refinement and sum it in each order. The operator on the four active links is identical, including the input and output labels. The same statement holds for the exact high masses $z_j$. Table orbit canonicalization only identifies equal diagonal probabilities. It does not justify equating an arbitrary pair of distinct conditional amplitudes. In particular, witnesses preserve the ordered spectator labels for the lower and upper comparisons before summation. Translation and reflection of a patch transport the same matrix identity, with the two exterior triples interchanged when the marked links exchange roles.

## Rational linear prices

Write $U_j,V_j$ for linear upper bounds on $X_j,H_j$, and $x_j,w_j$ for lower bounds. Given any positive rational $r_j,d_j$ and any nonnegative rational $m_j$ set
$$
 U_j=(r_j p_j+A_j y_j/r_j)/2,\quad
 w_j=h_j p_j\quad\text{or}\quad (Lp_j-U_j)/\gamma,\quad
 Z_j=(2m_jw_j-m_j^2p_j)/B_j.
$$
Young's inequality gives $X_j\le U_j$, so $H_j\ge w_j$. By $2m_jH_j\le m_j^2p_j+B_jz_j$, one has $z_j\ge Z_j$ even if the proposed lower bound is negative. For a merged column put $M_j=Y-Z_{1-j}$. Otherwise use the exact $M_j=z_j$. Then
$$
 V_j=(d_j p_j+B_jM_j/d_j)/2,\qquad
 x_j=L'p_j-\gamma' V_j,
$$
where the last support can be chosen independently. Thus $H_j\le V_j$ and $X_j\ge x_j$. The necessary linear inequalities are the following.

- In each merged cell require $Y\ge Z_0+Z_1$.
- At each fixed pair of counts, require the exact count-table $z_j$ to cover the sum of $Z_j$ in any one partition.
- In any two partitions of the same counts, require the sum of $U_j$ in the second partition to cover the sum of $x_j$ in the first. Likewise require summed $V_j$ to cover summed $w_j$. These are the shared real amplitude tests, including the signed swap. Taking the same partition twice gives local tests.

`swap31.py` stores the chosen rational parameters as integers over $10^7$, and supports by list index. It checks signs and indices and reconstructs all forms using upper spectral bounds on $A,B$ and lower bounds on the demands. The inequalities remain valid for these relaxed constants, including when $Z_j$ is negative. Coefficients after merging identical columns are rounded up at $10^{-12}$ before primitive normalization. This uses nonnegative probability columns. Floating arithmetic only selects the proposals.
