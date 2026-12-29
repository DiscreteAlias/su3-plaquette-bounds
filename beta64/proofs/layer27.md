# Occupied links and upper estimates

## 1. Four occupied links are allowed

Take the cyclic word $w=(e,a,c,b)$ along $+x,+y,-x,-y$. The tables store $(e,c,a,b)$. Denote the trivial, fundamental and conjugate fundamental by $0,+,-$. A **low word** has letters only in this set. Its two one-step fusion images lie in $0,+,-,6,\bar6,8$. No truncation is imposed on the other probabilities. The seven-class table includes a remainder. Two other tables combine all higher representations into $H$. The exterior is a fixed event on six other parallel links, recorded by vacancy counts, masks or signed histograms. Probabilities include that event.

In the positive slab representation let $K$ be temporal convolution, $H_0$ the complementary positive operator, $Z=\operatorname{Tr}(H_0 K)$ and $E$ the exterior projection. Trace out the other links in
$$
 R=\operatorname{Tr}_{\rm outside}\!\left(EK^{1/2}H_0K^{1/2}E/Z\right)\succeq0 .
$$
Write $\Pi_w$ for the square-word projector and $\Lambda_w=\prod_i\lambda_{w_i}$. The bare insertion $M_+$ multiplies by the fundamental trace around the square and $M_-=M_+^*$. For either sign let $T_{fw}=\Pi_f M_\pm\Pi_w$. Then
$$
 P_w=\operatorname{Tr}(R\Pi_w),\qquad
 D_{wf}=t\sqrt{\Lambda_w/\Lambda_f}\ \operatorname{Re}\operatorname{Tr}(RT_{fw}).
$$
Indeed, moving the two square roots of $K$ onto the two projectors gives the geometric mean of the input and output eigenvalues. The original right-hand $K$ in the insertion formula gives the input eigenvalue. Spectator factors cancel.

For a fundamental insertion fix $e,c$ and the exterior. For any real vector $x$ on the two leg labels the lower comparison used here is
$$
 \sum_{a,b} x_a x_b\left(\sum_f v_f D_{wf}-A P_w\right)\ge0 .
$$

| Retained crossing | $v_f$ | Safe $A$ |
|---|---|---:|
| All outputs | 1 | $3t^2$ |
| $+\to6$ | $\mathbf1_6$ | 0.3072814 |
| $-\to8$ | $\mathbf1_8$ | 0.4846699 |
| $+\to-$ | $0.06+\mathbf1_-$ | 0.2308314 |
| $-\to0$ | $0.05+\mathbf1_0$ | 0.0867726 |

A retained crossing can be $e$ or $c$. The indicator concerns only that edge. The negative orientation uses the conjugated comparison, at the same exterior, by applying the positive comparison at the conjugate exterior. For the octet the stronger analytic value $8\lambda_8/3$ is available.

**Reason for the extension.** Reflect through the $x$ bonds, using both planes of the torus. The six spectators and $e,c$ are crossings. At a retained crossing apply its output projection before evaluating the crossing variable at the identity. Sum the complete image on every other edge, including both legs. This leaves the spatial matrix kernel from the direct spectrum proof, multiplied by the positive unreplaced crossing kernels. The two leg input projections occur inside opposite half integrals. In a common orientation their factors are $k_a(U,T)=d_a\lambda_a\chi_a(UT^{-1})$ and the reflected conjugate of $k_b$. The half integrand in the vacuum-leg calculation can therefore be multiplied by $\sum_a x_a k_a(U,T)$. The reflected product gives precisely the quadratic form above. The other crossing features and their spectra are unchanged. See the cut geometry. This argument gives a matrix comparison, with no sign assertion for its individual off-diagonal entries.

## 2. An upper bound at fixed input

Use the Peter–Weyl basis $\sqrt{d_i}\,\rho_i(U)_{mn}$. For $A\subset 3\otimes i$ let $Q_{iA}^{kl}$ be the fundamental-index blocks of the orthogonal projector. The edge multiplication coefficient is a product of two Clebsch–Gordan coefficients times $\sqrt{d_i/d_A}$. Contract the fundamental color around the loop, and then contract the output of $T$ with its adjoint. Each output endpoint contraction gives one $Q$. Grouping the two input endpoints at each vertex gives, up to simultaneous conjugation,
$$
 T_{fw}^*T_{fw}
 =\prod_i\frac{d_{w_i}}{d_{f_i}}\ \bigotimes_i B_{w_{i-1}w_i;f_{i-1}f_i},
 \qquad B_{ij;AB}=\sum_{k,l}\overline{Q_{iA}^{kl}}\otimes Q_{jB}^{kl}.
$$

At a low corner $\bar i\otimes j$, the summands $r$ occur once. The eigenvalue of $B$ on $r$ is
$$
 b_{ij;AB}(r)=\frac{d_A d_B}{3d_i d_j}
 +\frac{\ell(i,A)\ell(j,B)}4(C_i+C_j-C_r).
$$
Use $C_0=0$, $C_{3,\bar3}=4/3$, $C_{6,\bar6}=10/3$, $C_8=3$. The slopes for $0\to+$, $+\to-$, $+\to6$, $-\to0$, $-\to8$ are respectively $0,-1,1,-2/3,2/3$. To derive the formula, expand $Q=d_A I/(3d_i)+\ell\sum_a t^a\otimes T_i^a$. The symmetric, alternating, singlet and traceless projectors give the displayed slopes. The contraction uses $\operatorname{Tr}(t^a t^b)=\delta_{ab}/2$ and the minus sign of the dual generator. A second calculation using the swap and trace projectors checks all 5,297 squared norms for the 81 low inputs, including zeros.

Let $n^2_{wf,\eta}$ be the resulting eigenvalue of $T^*T$ at the tuple $\eta$ of corner labels. For fixed positive output prices $q_f$ put
$$
 H_w=\max_\eta \sum_{f:v_f>0}
 \frac{t^2 v_f^2\Lambda_w}{A^2\Lambda_f q_f}\ n^2_{wf,\eta},
 \qquad B_w=H_w\sum_{f:v_f>0}q_f P_f .
$$
Writing $R=Z_0^* Z_0$, apply Hilbert–Schmidt Cauchy–Schwarz to $Z_0\Pi_f$ and $Z_0\Pi_w T_{fw}^*$ and use the prices on the two factors. The common corner decomposition bounds the second squared norm by $H_wP_w$ after summing outputs. This gives
$$
 \sum_f v_f D_{wf}/A\le\sqrt{P_w B_w}.
$$
Crucially the maximum is taken **after** the sum. All channels from one input must use the same corner distribution.

For equal legs the lower bound gives $P_w\le B_w$, including $P_w=0$. For mixed legs take $x\ge0$ and arbitrary $h_w>0$. Young's inequality gives the linear consequence
$$
 \sum_{a,b} x_ax_b\left[(h_w-2)P_w+B_w/h_w\right]\ge0.
$$
Use the transposed prices for the exchanged pair. Reflection in $x$ with simultaneous conjugation exchanges the legs while preserving the fixed crossings and exterior. Thus the two mixed terms have identical probability coefficients. The checker verifies the exchange at every table index. Exact output masses can be enlarged to their recorded bins since their prices are positive. All upper costs are rounded outward.
