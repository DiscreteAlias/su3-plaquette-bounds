# Joint occupied and vacuum supports on axial masks

Assume the Wilson slab at $32/5$ on even side at least four, the fixed-crossing reflection, and the transfer and Fourier comparisons of the prior slab, multiplicity and real-character audits. Each row below is a necessary consequence. The computation does not construct the complete seven-link state.

## One common bill

Use the cyclic masks and ordered probabilities $W_f(d,a,b)$ of the prior adjacent calculation. The central $x$ link has class $0,1,2$ for vacuum, either fundamental, or higher. Fix one or two distinct selected directions $I\subseteq d$. Rows and columns are masks $a,b\supseteq I$. For nonnegative prices $q=(q_0,q_1,q_2)$ with $q_2>0$, set
$$
 P_{g;ab}=W_g(d\setminus I,a\setminus I,b\setminus I),\qquad
 U_{ab}=\sum_f q_f W_f(d,a,b).
$$
The selected private paths are initially vacant. For the two sources $g=0,1$, take any two real symmetric PSD matrices $B_g$ in these mask indices. Let $C$ be symmetric and entrywise nonnegative. Wherever $C_{ab}=0$ require $(B_g)_{ab}=0$ and omit that entry in the formula. The inequality is
$$
 \boxed{\displaystyle
 \sum_{ab} C_{ab}U_{ab}\ \ge \sum_{g=0,1}k_g\sum_{ab}
 \left(2(B_g)_{ab}-\frac{(B_g)_{ab}^2}{C_{ab}}\right)P_{g;ab}.}
$$
The coefficients $k_g$ below include all insertions used for each input. In particular, a single diagonal entry gives $U\ge k_0 P_0+k_1P_1$ at that entry. A comparison at a lone unequal pair is not assumed.

### Proof

For each ordered exterior event use the common unnormalized positive density $R_{ab}$ of the central link and the selected private paths. These are four or seven links. In the one-path case the same density is a marginal of a larger patch when its extra links are summed. The other opposite crossings have the fixed occupancy in $d$, and the remaining arms have the spectator occupancy in $a,b$. Trace weights are given by this one physical slab throughout. The price operator $Q$ on the selected links pays $q_f$ at occupied private paths and central class $f$, zero elsewhere.

For each exact input $s=0,+,-$ let $\Pi_s$ select that central label and private vacuum, and $P_{s;ab}=\operatorname{Tr}(R_{ab}\Pi_s)$. The last two inputs sum to $P_{1;ab}$. A channel $\alpha$ from $s$ has a map $V_\alpha=V_\alpha\Pi_s$ with the exact input/output transfer factors included. Define $D_{\alpha;ab}=\operatorname{Re}\operatorname{Tr}(R_{ab}V_\alpha)$. The lower comparison in the prior audits reads
$$
 D_\alpha\succeq L_\alpha P_s
$$
on real quadratic forms (take the symmetric part). Indeed the unselected opposite crossings are positive character kernels, and the reflected halves may be tested with the same arbitrary real linear combination of spectator arm labels. Occupied arm labels simply sum the corresponding nontrivial kernels. This is the axial bond reflection with the selected projections applied before fixing the crossing variables. The same argument without insertion gives $P_s\succeq0$.

Use a channel only if its range has positive price. Write $V_\alpha^*Q^{-1}V_\alpha\preceq S_\alpha\Pi_s$ with $S_\alpha>0$, inverting only on paid spaces. Put $E_\alpha$ equal to the projection onto the range of $Q^{-1/2}V_\alpha$. Then
$$
 Y_{\alpha;ab}=\operatorname{Tr}(R_{ab}Q^{1/2}E_\alpha Q^{1/2}),\qquad
 |D_{\alpha;ab}|^2\le P_{s;ab}\,S_\alpha Y_{\alpha;ab}.
$$
This follows by trace Cauchy and $V_\alpha V_\alpha^*\preceq S_\alpha Q^{1/2}E_\alpha Q^{1/2}$. For one chosen mixture $V_\alpha=\sum_R v_R V_R$ of output branches, $V_\alpha V_\alpha^*$ contains the off-diagonal operators $v_R v_T V_RV_T^*$ as well as the diagonals. Orthogonality of the branch labels removes cross terms in $V_\alpha^*Q^{-1}V_\alpha$. It imposes no vanishing of the cross terms in the density.

All chosen ranges $E_\alpha$ are mutually orthogonal. Different fundamental insertion sign lists give different exact private-path labels. With sign list fixed, the three exact inputs give distinct central output trialities. For a vacuum input with two paths the different retained branches have distinct central representations. A single higher-character vacuum insertion has private labels in its own conjugate pair or the adjoint, disjoint from all the fundamental insertions. These distinctions survive the diagonal prices. The occupied case uses just one mixture per input and sign list. Thus $\sum_\alpha Y_{\alpha;ab}\le U_{ab}$.

For each channel use $B=B_{g(s)}$. Entrywise Young gives
$$
 C_{ab}Y_{\alpha;ab}\ \ge 2B_{ab}(L_\alpha/S_\alpha)D_{\alpha;ab}
 - (B_{ab}^2/C_{ab})(L_\alpha^2/S_\alpha)P_{s;ab}.
$$
After summation use the PSD comparison against $B$ in the first term, then add channels. Each input sign in class 1 has the same sum of charges $k_g=\sum_{\alpha\leftarrow s}L_\alpha^2/S_\alpha$ by conjugation. Any nonnegative smaller coefficient for a class is valid as well. When its mask sum is negative, the covered $CY$ contribution for that class is already nonnegative. When its mask sum is nonnegative the reduction weakens its lower bound directly.

## Charges

Let $t=\lambda_3$. For a single path the vacuum coefficient is
$$
 k_0=18q_1 t^6+q_2(72\lambda_6^6+64\lambda_8^6).
$$
Use the three normalized real characters of the prior high-character audit, testing on the axial halves. The lower bare amplitude for character $r$ is $\sqrt{N_r}d_r\lambda_r$ by the Fourier bound, while the squared transfer factor is $\lambda_r^{-4}$ on the unit vacuum image. Here $N_r$ counts distinct conjugates and $d_r$ is the representation dimension. Omit the first character if $q_1=0$.

For each occupied central sign consider both matching and opposite fundamental insertions. In the convention including the extra factor $t$, the available triples $(L,v_{\rm low},v_{\rm high})$ are
$$
 \begin{array}{c|ccc}
 \text{matching}&(2\lambda_6,0,1)&(3t^2,1,1)&(.2308314,1.06,.06)\\
 \text{opposite}&(8\lambda_8/3,0,1)&(3t^2,1,1)&(.0867726,1.05,.05).
 \end{array}
$$
The projected squared norms before transfer are $d_R/9$ by the open-path integral. Including $t$ gives squared transfer factor $1/\lambda_R$. Divide each amplitude pair by its demand $L$ and take any segment between normalized pairs. Its points $(x,y)$ have demand one by the linear Fourier comparison. Minimize the following positive quadratic along each segment, dropping any pair that touches an unpaid output,
$$
 S_+=x^2/(3tq_1)+2y^2/(3\lambda_6q_2),\qquad
 S_-=x^2/(9q_0)+8y^2/(9\lambda_8q_2).
$$
Zero terms on unpaid outputs are omitted. The code uses $k_1=1/\min S_++1/\min S_-$. The relative signs refer to the central input, so the same formula holds for both conjugate inputs.

For two paths use the vacuum projected comparison in the prior slab audit and the occupied extension in the second multiplicity review. For a sign list $\sigma$ and each vacuum central output $R$ of rank $r_R$ including multiplicity, the bare demand is $r_Rt^2$, the bare squared norm $r_R/9$, and the squared transfer factor $1/(\lambda_Rt^6)$. Thus
$$
 k_0=9t^{10}\sum_{\sigma,R} r_R\lambda_R q_{f(R)}.
$$
For an occupied input use only equal insertion signs. The four allowed weighted combinations $\sum c_R Q_R$ have marginal $\kappa I$ on each inserted color and the occupied input together. This is the stronger marginal in the second multiplicity review. Their bare demand is $3\kappa t^2$, bare squared branch norm $r_R/27$, and squared transfer factor $t/(\lambda_R t^6)$. Select the better admissible combination for each of the two sign lists and sum the resulting
$$
 27t^9(3\kappa)^2\bigg/\sum_R \frac{c_R^2r_R}{\lambda_R q_{f(R)}} .
$$
These are precisely the prices from `retained28.charges(2)` and `occupied28.two(q)`.

## Exact replay

A proposal contains $d,I,q$ and two integer Gram factors $G_g$ with $B_g=G_gG_g^T$, then the integer matrix $C$. The floating search only proposes them. The row function checks the masks, shapes, support and signs, applies the prior lower enclosures, and computes every charge rationally. It divides by each ordered wing orbit size, combines repeated columns and rounds coefficients upward on a $10^{-12}$ grid before primitive normalization. This last weakening uses only nonnegative probabilities. The resulting test is required on the common wing marginals. The proof uses actual branch mixtures within that state and eliminates their unrecorded entries by a price. It does not certify compatibility of every off-diagonal across all placements.
