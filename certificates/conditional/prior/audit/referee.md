# Independent referee report on Range, Conditional and Star

## Scope and verdict

I reconstructed the finite-volume argument for the four-dimensional periodic Wilson SU(3) model with even side at least four. B, C and S below denote the printed page numbers of Range.tex, Conditional.tex and Star.tex. The volume-independent claims concern the mean of a single unoriented plaquette, with normalized Haar measure and the factor of one third in the real trace. I find the correction through coupling five supported. I find no unresolved invalidity in the early inequalities carried into the later endpoint calculation. The Star calculation by itself still falls short of the full correction at six. The result is a mathematical audit with exact arithmetic checks. I have no proof-assistant formalization.

This review treats the proofs and the four witness tables as inputs. I did not rely on previous referee conclusions, earlier numerical output or an optimizer. My implementation reconstructs the interval inequalities and the contact counts. It imports no original verifier. The original choices of trial parameters and dual multipliers are used, so this is not a second search for them. The later Path, Joint, Adjacent and Signed programs require additional review beyond this report. I checked the early interface with Joint and its one-link energy and tail estimates. I did not use any of the proposed local obstruction models as evidence about the Wilson law.

## 1. Transfer and reflections

**Transfer and gauge projection, B3–4.** Write $A_R=d_R c\lambda_R$, with $c=\int e^{\beta h}$. The nonnegative series for $A_R$ comes from tensoring the six-dimensional direct sum of the fundamental and its dual. The sum of dimensions with their multiplicities at order $j$ is $6^j$. Thus $\sum_R d_R A_R=e^\beta$, also giving locally uniform absolute convergence of the termwise differentiated series. In the Peter–Weyl decomposition the link convolution has spectrum $\lambda_R$ with multiplicity $d_R^2$, and its derivative is trace class. At positive coupling all labels have positive weight. The gauge-averaging projection $P$ commutes with the central convolution and gauge-invariant multiplication. Integrating each intervening layer of normal links gives $KP$. Cyclically isolating the chosen bond leaves

$$
   H=P W(KW)^{L-1}P,\qquad
   Z=\operatorname{Tr}(HK),\qquad
   X=H^{1/2}K^{1/2}/\sqrt Z .
$$

For even side the remaining product is a palindrome about the opposite crossing, hence $H\ge0$ for reflection-symmetric deletions too. This construction also gives $PH=H$. A joint link projector $D$ commutes with $P,K$, so $\|XD\|_{HS}^2$ is a probability and a positive-mass label assignment admits an invariant tensor at each vertex. The density on color indices within a sector need not be scalar.

For one marked edge,

$$
 P_R=\lambda_R\operatorname{Tr}(H K_{\ne e}D_R)/Z,\qquad
 u_L-t=\sum_R P_R\lambda'_R/\lambda_R .
$$

Here $K_{\ne e}$ acts as identity on the marked link and $D_R$ there has finite rank. Cyclicity and trace-norm convergence justify this calculation without pulling $D_R$ through $H$. The derivative is taken on one normalized face. A global derivative would introduce an erroneous volume factor.

For a local map $W_0$ from crossing eigenvalue $k_i$ to $k_o$, cyclicity gives the pairing of $XW_0^*$ with $X$ as the real part of $\sqrt{k_o/k_i}\operatorname{Tr}(H W_0 K D_i)/Z$ on that input. Untouched link factors cancel. This is the source of the transfer square roots in the square, pair and single-input tests. With $W_0^*W_0=D_i$ the squared trial norm is the input mass. A nonnegative output metric is used by completing the Hilbert–Schmidt square. Unbounded diagonal metrics are legitimate by finite sector truncation and the derivative estimate. All inverse weights on changed links in these early tests act on finite sets of labels.

**Side four, B2–3, B8, C5, S8.** The bond reflection has two interfaces. For side four their far endpoints occupy two different layers, allowing independent choices of a far-half gauge at all crossing endpoints. With normal links identity the crossing matrix kernels have the order $x y^{-1}$ upon choosing both plaquette words based on the same side. A reflected half can have a complex amplitude provided its partner is its reflected conjugate. A character coefficient can be positive even when the pointwise weight changes sign. In a site reflection, condition on tangential links on both fixed planes. The two interiors at side four are distinct and the planar three-link paths remain in opposite halves. No general diagonal reflection on the periodic lattice was used. At side four a backward temporal step also remains distinct from the forward one in the rotated trial.

**Small positive beta, B5–6 and B13.** For the rotated deletion vectors $V,D$, the three masses from deleting four, three and two crossing faces are $p,p+s/4,p+s/2+o/2$. The determinant gives $8po\ge s^2$. Each rejected square costs at most $(1+\epsilon)l^2(1-p)+(1+1/\epsilon)\|V-lD\|^2$ before the contact penalty. The three available square tests have six ordered contacts, yielding the deductions $o/9+h/18$ inside $m$. The first trial bound can be truncated to zero before reducing a coefficient on an interval. At $l=1,\epsilon=1/2$, $m\ge p-12q\ge1-16q$. For a planar perimeter, site reflection followed by the surviving short-direction bond reflection gives the mean at least $t^2$ in the six-hole law. There are four squares and twelve planar perimeters. Cross-counts $12,96,132$ are ordered. The doubled-cost version gives B6 equation (7).

The first nine exact moments give $t<.204,\ w<.0013,\ r>1.8$ and $\nu_F<2$ on the interval ending at three. In detail, $c''$ is the Laplace transform of the positive measure $h^2 dg$. Hence $c'''/c''$ increases and stays below one half there. This makes $c''-.575c'$ decreasing with positive endpoint. The inequalities $t'>0$ and $r=c''/(tc')-1$ give the desired bound for $r$. The mean Taylor index $\nu_R$ is nondecreasing by variance, and its first possible degree is $a+b$. This settles the derivative comparison on the entire open interval at zero. The worst substituted scalar margin is greater than 0.24960080698. There is no appeal to truncating a strong-coupling approximation to the lattice law.

**Later scalar steps, B7–13.** Conditional on the seam, the two Haar wing words are independent, so a dimension-$d_j$ summand has squared complex trace norm $d_j/9$. The conjugate charge uses a distinct orientation and the real part halves that norm. The singlet, reversal, symmetric and adjoint weights therefore use $\sqrt{18/d_j}$. The real sum of the unscaled projected traces is $18h_1h_2$, where $h_i$ here denotes a normalized plaquette trace. In the axial comparison, a trivial crossing gives $t d_j$ times the remaining single-face trace after integrating out the first color. With both crossings active, subtracting the minimum coefficient leaves a positive kernel and gives the product lower bound. Distinct labels are preserved under group convolution, including the noncentral projected kernels.

For the marked metric, sum the six perimeter placements and one seam placement before applying the comparison. The resulting coefficient is $\lambda_j(1+b_j^*/6)$. Six distinct pairs per edge after global averaging account for the factor $9t^4$. For the one-square occupancy metric, the twelve pairs containing the square have twenty-four surviving ordered contacts with the same seam, giving $h/36$. The flat vacancy tangent follows by site reflection. The two bent-corner insertions are disjoint, since one activates the first leg and the other leaves it vacant. Their source lower bounds are the intersections inside a common vacancy, $2p-v_0+s/4$ and $2p-v_0$. The factorial comparison follows directly from $(N-j)(N-j-1)\ge0$ for integer $N,j$.

**Incidence and contractions.** I grew the shapes directly at the mark, on sides four and six and on the infinite cubic lattice. The counts coincide. All pair supports lie within the same coordinate box with coordinates from −2 to 2. The 46 supports yield 1,035 unordered pairs. The original square trial and the different-seam pair trials eliminate 272 by center mismatch, even when all center-zero seam options are allowed. In the remaining 763 contacts, two changes of shared/exclusive perimeter edges force independent fundamental vertex types on the two sides. Conjugation doubles their multiplicity, so the squared Schmidt bound is $1/18$. If only a seam is shared it is the mark, and the trivial label is absent. The endpoint multiplicities are then at least 18. I independently reproduced all directional mass categories and used their counts in the dual reconstruction.

## 2. Conditional sources and noncommuting operators

**Rotated Gram estimates, C3.** The marked-edge part of the intact two-leg vacancy has mass $s/4+o/2$. Splitting the vectors by this mark and applying Young's inequality separately gives C(2). With one leg active and one vacant, the boundary factors $v^{-1}$ and $1-v^{-1}$ give the Gram entries $s/4,a/4,h/4$ and hence $h-2xa+x^2s\ge0$. The rejected part in C(3) loses the event of an active mark and either leg active, of mass $f+3h/4+a/2$. The two bent choices admit the B11 corner outputs with the mark vacant. Those are disjoint from the active-mark event. The rescaled empty-source circulation gain is $w[(2\gamma-\gamma^2)p+2\gamma r z]$. The auxiliary $z$ is an unnormalized active mass, so $0\le z\le p$.

**Single input, C4–5.** With a fixed input sign, Haar integration over the three initially vacant edges contracts both fundamental indices uniformly. The squared norm retained by a summand of dimension $d_j$ is $d_j/9$ for an oriented trace and $d_j/18$ with its real-unit coefficient. Intertwining with the two independent endpoint groups makes this a scalar on the nine-dimensional input. The opposite sign is separated by the other three output signs or the exceptional label. Hence $W_j$ is an isometry on its input. The local eigenvalues are $t$ and $t^3\lambda_j$, giving the transfer ratio $t\sqrt{\lambda_j}$.

Projection on the common link inserts the summand projection inside the pair of color matrices. The two plaquette words can be based with that link first. The projector commutes with its tensor action, and Peter–Weyl orthogonality removes the other summands. Fixing the link to identity is done after this projection. The signed temporal factor is a positive convolution on its Fourier support. The singlet contribution to the normalized $h$ insertion is $t v(g_2)h(g_1g_2^*)$. Its relative eigenvalue is $\lambda_J/(18\lambda_L)$, with $J$ a fundamental or dual neighbor of $L$. The full relative eigenvalue is $\nu_L/\beta$. The factor 18 contains the $1/3$ color contraction and the oriented $1/6$ trace weight.

For degree $D$, use $d_L/d_J\le2(D+2)/(D+1)$ and $\sum_{J\sim L}d_J\lambda_J/(d_L\lambda_L)=6\nu_L/\beta$. After subtracting the singlet the ratio is at least $D(D-1)/(3\beta(D+1))$. This covers $D\ge9$. At the trivial label there is equality. My finite test used all degrees one through nine, 280 cells and order 94. Its nontrivial margin exceeds 0.04255. The different enclosure explains why this differs from the source margin.

**Opposite inputs and output multiplicity, C6 and S8.** Two vacant legs contract independently. For fixed input signs and inserted orientation the norm of the $h$ multiplication component is $\sqrt{d_i d_j}/54$. The transfer ratio is $\sqrt{\lambda_i\lambda_j}$. Thus a channel term in the Cauchy bound for the unscaled insertion costs $\sqrt{d_i d_j/(\lambda_i\lambda_j)}$ after multiplying by 54. The double-singlet map exchanges the two opposite pairs and is injective on its compatible signed patterns. Its total cost is at most $o_{FF}$, leaving $(54t-1)o_{FF}$.

With an output gap or higher label, the opposite position is fixed. Without either, the only overlapping possibility has two reversed fundamentals on opposite edges, giving alternating signs and exactly two possible opposite input pairs. In Cauchy–Schwarz divide each output budget by its multiplicity, so the term $X^2$ gets factor two. For equal cyclic input signs use the two squares of the sets $\{3,6\}$ and $\{1,8\}$, with the double gap omitted. For unequal signs use the two crossed products. This yields precisely the maximum of the two S8 costs. One-gap outputs exclude the coherent three-link event $h_1$. Fully active outputs avoid $f_t,f_h$ and the fundamental circulation. At most two exceptional links can be higher, so the all-higher event is disjoint too. Missing fundamental inputs in $o$ have at least one available higher charge. A rounded-down gain bounded by the higher price suffices.

The fixed-input higher test C(8) restricts a contacting spectator to three coherent fundamental edges. With the marked link fundamental this permits a circulation or a reversal at the mark, bounding its mass by $f-f_h-3f_t/4$ before the optional all-higher deduction. There are twelve ordered choices. Young's inequality gives the coefficient $-lgf_t/j$ on the right of C(8).

**Contained contacts, C7–9.** For a square inside a pair with seam away from the mark, the only possible square input for contact is on the pair seam. An exceptional link elsewhere disagrees with the coherent signs or labels of the three outer edges. Multiplying the two real normalized traces gives coefficients $\sqrt{d_i/18}$, so $W_{li}\phi_{D'}=\phi_i$ and $W_{li}^*\phi_i=\phi_{D'}$ on the local support. The coefficient sum over active outputs is $(17/18)\sqrt w$. There are 36 contained contacts and two orders. Their cost divided by $4w$ is $17\alpha\omega w\,\overline Z$. The two-active-block test in C(10) controls the excess over $U$. Indeed $(T+k_0(x+y)/2)/((1+x)(1+y))$ decreases for $x,y\ge r$ if $k_0\le 2T$. The one-trivial-block comparison has coefficient $T(1+x+y)$, which suffices too. I checked these sign conditions for every such trial in the dual tables.

**Partial traces, C8 and S7.** Let $W=\sum_i |i\rangle W_i$ and $V=\sum_i |i\rangle V_i$ use the same output basis on the shared links. Extend each map by the identity on the other's exclusive links. After permuting tensor factors their overlap is $\sum_i W_i^*\otimes V_i$. It factors through the column of $W_i^*\otimes I$ followed by the row of $I\otimes V_i$. Consequently

$$
 \left\|\sum_i W_i^*\otimes V_i\right\|
 \le \|\operatorname{Tr}_{\rm shared}WW^*\|^{1/2}
      \|\operatorname{Tr}_{\rm shared}VV^*\|^{1/2}.
$$

No commutation through the transfer state or through an input projection on the same link is needed. If two adjacent links are shared with a noncontaining pair and the exceptional input is the second shared link, its output is restricted to the reversal. The two exclusive endpoints have fundamental type, and conjugate orientations are distinct. The trace bound is $18g$ and multiplicity at least 18, giving $g$. For either exclusive exceptional link the charged internal vertex and two endpoint types give multiplicity $18d_j$ with both signs. This gives the larger $\rho_2$ in C9. In these 16 contacts the two exclusive adjacent edges of the square must be active on the pair input with its two shared edges vacant. The reverse direction forces the marked edge vacant with two adjacent outer edges active. These are the masses $a/4$ and $(a+h)/4$.

**A clarification about positivity, C10.** The color replacement is valid in the presence of the entire spatial block. Write $\Phi_\pm(X)=(\operatorname{Tr}(X)I\pm X^T)/2$. The Choi matrix is $(I\pm{\rm swap})/2$, an orthogonal projection. Thus $\Phi_\pm\otimes{\rm id}$ is positive on arbitrary entangled inputs. In particular $A_L\succeq m_+I$ implies $\mu_6\succeq 2m_+I$. Partial transpose alone would not justify this step. For the adjoint, $\mu_8=r_-I-B_L/3$ gives the stated lower bound. This direct high-transition supplement is independent of the main dual. The all-higher gain uses $\Psi=18h^2-3h-1$ and the degree polynomial $(j^2-2j-2)/2$ at six. Degrees at least four automatically give at least 3. I checked the low degrees, the gain coefficient $>0.0015377$, the separate single-input comparison through degree 18 and its omitted-mass cost $<3.355\cdot10^{-8}$.

## 3. Independent computation of the four channels

For a spatial representation $L$, use the conventions of S4. Temporal integration gives $3\int\operatorname{Tr}(gX)\bar g\,dg=X^T$. Taking $X=g_2^*$ in the singlet produces $\bar g_2$. Taking $X=g_2$ in the swap produces $g_2^T$. This distinction fixes the sign of the transpose. With $S=A_L^{T_1}$, the four ratios in the order singlet, reversal, symmetric, adjoint are therefore

$$
 (B_L/3,\ (r_+I-S)/2,\ (r_+I+S)/2,\ r_-I-B_L/3).
$$

The Haar differentiation derivation in S4 gives the Casimir term with sign $+6(C_J-C_L-4/3)/\beta$. For an independent check I instead interpolated the kernel on the tensor summands. Let

$$
 Z_+=\sum_a T_a\otimes T_{L,a},\qquad Z_-=\sum_a(-T_a^T)\otimes T_{L,a},\qquad
 z_I=(C_I-C_L-4/3)/2 .
$$

On $F\otimes L$ the at most three summands $I$ have distinct $z_I$. Indeed their possible values for $L=(p,q)$ are $(2p+q)/6$, $(-p+q-3)/6$ and $(-p-2q-6)/6$, with inadmissible terms dropped. If $P_I$ is the Lagrange polynomial with $P_I(z_K)=\mathbf1_{I=K}$, then $A_L=\sum_I b_I P_I(Z_+)$ for $b_I=\lambda_I/\lambda_L$.

Partial transpose is linear and reverses only the first factor of a product. The two required identities are

$$
 Z_+^{T_1}=-Z_-,\qquad
 (Z_+^2)^{T_1}=Z_-^2+\tfrac32 Z_-.
$$

For the second identity, set $E_a=-T_a^T$. The difference from $Z_-^2$ is $\sum_{ab}[E_b,E_a]\otimes T_{L,a}T_{L,b}$. Antisymmetrizing the second tensor factor gives half its commutator. The contraction $\sum_{ab} f_{abc} f_{abk}=3\delta_{ck}$ in the trace-$1/2$ convention gives the positive $3/2$. In particular, using a multiplicative rule for partial transpose would lose this term.

For $P_I(z)=u+vz+wz^2$, evaluate $s_{JI}=u-vz_J+w(z_J^2+3z_J/2)$ on $J\subset\bar F\otimes L$. Then $S_J=\sum_I b_I s_{JI}$. The coefficients of $b_I$ in $\mu_3,\mu_6$ are $(d_I/d_L\mp s_{JI})/2$. The coefficients of $b_K$ for $K\subset\bar F\otimes L$ in $\mu_1,\mu_8$ are $\mathbf1_{J=K}/3$ and $d_K/d_L-\mathbf1_{J=K}/3$. All are nonnegative. This follows from the positive color projections and was also checked in exact arithmetic for every finite block. Their channel sums are $1/3,1,2,8/3$ respectively.

On the trivial spatial block both S(3) comparisons hold with equality. For $D\ge34$, the active sum is at least $D(D-1)/(3(D+1))$ from C5. Multiply by $1/20$ or by $\min(t,km,kn)$ as appropriate. For degrees one to 33 the interpolation test covers 411,840 block and interval combinations, including every corner of $1\le k\le3,\ 0\le b\le3/2$. The lower margins are 0.00823136 and 0.07146285. Affinity covers the interior. The input pairing factor is $3t\sqrt{\lambda_j/d_j}$, so the trial amplitude $t^2\sqrt{d_j\lambda_j}$ gives $3t^3\lambda_j\mu_j$. This recovers the S(4) source gains $t^4$, $3t^5$ and $t^4(6m+8n)$, with the gap, reversed edge or higher label identifying the unique input position. Fixed spectator labels on other parallel opposite links preserve the reflected comparison. This justifies the marked-position version later used in Joint.

## 4. Weighted Star contacts

**Moments and diagonal cost, S3 and S6.** Summing over the four incident wings with the mark vacant gives means $4p,2\sigma,\sigma,2o,2a,h,3(s-\sigma)$ and factorial moment $12U$. There are $\binom{10}{6}=210$ count vectors. The first six means and the total imply the seventh. On a fundamental mark the vacant-wing mean is $\sigma$ and the single-fundamental means are $2a_{FF},2o_{FF}$. Their missing square masses have sum at most $B=4Q-s+\sigma-f_h-4\mathcal V$. This gives the sign-sensitive term $2\max(0,-y_1,-y_2)B$. It also permits replacing the bound by the actual two-fundamental marginals in the refined model.

All trial outputs have fundamental mark and at least two active edges on the selected wing. A positive metric with $x,y_1,y_2>-1/4$ therefore cancels in the pairing. For a given source type its own coefficient drops out of the output denominator. This explains $d-x,d-y_1,d-y_2$ where their corresponding numerators are nonzero. The extra $g_1$ term uses twelve ordered choices of a second vacant path. The seven holes preserve the needed axial reflection. Distinct output patterns for the same chosen wing are orthogonal.

**Mixed norm, S7.** The vacant input and the fixed signs of the two leg inputs and the opposite input have different charges at the two internal path vertices. Their reduced operators therefore have orthogonal support. For a fixed sign on a leg the endpoint types are $j,F$ up to duality and one internal vertex has fundamental type. The multiplicity is at least $9d_j$, including $j=1$. Dividing the block trace of nine times the squared amplitude by this multiplicity explains the full factor $18\alpha_a^2b_a^2t^4$ for the adjacent gap. A smaller scale without this factor is generally invalid. For the opposite input the two groups $\{1,8\}$ and $\{3,6\}$ have different orientations on the traced mark and on the remaining endpoints. Each group has four fundamental vertex types, hence multiplicity at least 81. The opposite singlet and adjoint share a block and must split the norm budget. Twice their rescaled squared amplitudes add to at most $(1-\theta)+\theta$. For the other group use $2(3t+6m)\le18t$. The empty circulation has 18 equal weights.

For clarity, freeze the two untouched paths in each contact. Let $R_i$ multiply by the appropriate squared output scale on path $i$, $P_i$ be its input restriction, and $T_i=R_i^{-1/2}W_i$ on nonzero output scales. Both used paths are outside the three counted low classes at a joint output. Thus the metric is the same scalar $d_*$ there, evaluated on the untouched paths alone. The bound just derived and the partial-trace inequality give $\|T_j^*T_i\|\le1/18$. More explicitly the overlap on that sector is

$$
 W_j^*D^{-1}W_i=d_*^{-1}
 (P_jR_i^{1/2}) T_j^*T_i(R_j^{1/2}P_i).
$$

The scales cross to the spectator input of the other map only. The common $g_1$ count is frozen on the two unused paths for this calculation. Cauchy–Schwarz in the Hilbert–Schmidt trace followed by $2uv\le u^2+v^2$ gives the ordered sum $J_{\rm mix}$ as printed. Both fractions of this last inequality are needed. No extra independence between wings is assumed.

**Additional S8 rows.** With the two transverse paths vacant, site reflection of the real bad-path indicator minus $\xi$ times vacancy gives the quadratic with terms $\xi^2P_4,-\xi P_3/2,P_2/2$. For the rotated rejection, the flat saving follows from two reflected leg failures and its tangent. Alternatively the successful mass removed from $p+s/2+o/2$ includes $U+\mathbb E_0[NC]/12$, by averaging ordered wing choices. In the all-higher propagation test the two edge ranks are 72 and 64. Six ordered contacts at most $J_*(h/4)/64$ each give the correction $h/128$ after taking out $3J_*$. When replacing a positive gain by its lower endpoint, first take its positive part if the remaining expression can be negative. A weaker signed row then follows by dropping the positive part.

## 5. Exact recomputation, endpoint interface and limits

**Reproduction.** Run the following from a workspace containing the extracted Star archive. Supply its directory as the last argument if the directory name differs.

~~~sh
python3 -B audit/foundations/verify_early.py --star star
~~~

The attached verification.log is the output. The code uses signed Weyl alternants on the two-dimensional Laurent torus through order 94. It extracts the coefficient at $(p+q+2,q+1)$ after multiplying the Weyl denominator by the appropriate power of $x+y+xy+x^{-1}+y^{-1}+(xy)^{-1}$. It checks the complete dimension identity at each order. For interval constants in the linear rows it uses order 46, monotonicity of the mean Taylor index, and outward rational bounds on a $10^{-17}$ grid. For the color comparison it uses order 94 and a $10^{-15}$ ratio grid. The positive omitted term is bounded by $\beta^{n+1}/[(n+1)!(1-\beta/(n+2))]$. For the index-weighted series use $(n+1)\beta^{n+1}/[(n+1)!(1-\beta/(n+1))]$.

The code subtracts nonnegative multiples of the necessary inequalities and signed multiples of exact equalities. It recomputes a lower bound from the remaining constant plus all negative coefficients, using the unit upper caps on these early coordinates. It ignores the saved residual entries in the Range file. For B the contradiction residual is positive under an assumed failure. For C and S the objective is $q+\eta Q\le y$, compared with $4w_{\rm upper}$ times the bracket at the left endpoint. The denominator on the left of a C marked row uses the lower bound on $w$, since the numerator $q+(\tau-1)Q$ is nonnegative. All interval endpoints are rational and coverage is checked.

| Stage | Closed cells | Lower margin, rounded down |
|---|---:|---:|
| Range, 3 to 6 | 319 | 0.00029296211 in its contradiction row |
| Conditional, 4.6 to 6 | 235 | 0.00004717505 in $y$ |
| Star, 4.8 to 5 | 46 | 0.00000383944 in $y$ |
| Star, 5 to 6 | 244 | 0.00002184251 in $y$ |

Together with the small-coupling argument these give the strict full correction $u_L>t+72t^5t'$ through five. The continuation uses a fraction $1-\tfrac7{25}(\beta-5)$ from five to six. The independent Star point bounds are $u_L(5)>0.38276479$, $u_L(5.5)>0.42761314$ and $u_L(6)>0.46833415$. At six the Star lower bound in $y$ is 0.29828651834, below the desired $72t^6\simeq0.40972128200$. The sign of the actual difference at six does not follow from this early certificate.

**Energy and the infinite tail at six.** In Joint the charge is $g_R=(\nu_R-6t)/(\nu_F-6t)$. I obtain lower bounds 2.09217879, 1.94366788 and 2.99213666 for the symmetric, adjoint and degree-at-least-three bins. For the last, test degrees three through five separately and use $\nu_R\ge6$ above them. For each neighbor $J$, appending one tensor step gives $W_{n+1}(J)\ge W_n(R)$. At six this implies $A_J/A_R\ge\mathbb E_R[1/(n+1)]\ge 1/(\nu_R+1)$. The dimension ratio $d_J/d_R\le3$ then gives $r_R\le3(\nu_R+1)$ for the maximum adjacent eigenvalue ratio. Replacing the projected density by its absolute upper bound gives $\Pr(R)\le d_R^2\lambda_R\Pr(0)$. Squaring the ratio estimate and using Jensen once more,

$$
 \mathbb E[r_R^2\mathbf1_{\deg R\ge35}]
 \le 9\sum_{n\ge35}(n+1)^2 6^n/n! <2.356\cdot10^{-9}.
$$

Here the Taylor index dominates the degree, and the complete dimension sum is essential. This justifies the global single-link tail input. Each subsequent application still needs the correct row-specific multiplier. The six-label plus tail aggregation in Joint merges the two sole-higher path bins when loading the old counts. Its coherent, reversal, higher and gap assignments use the factors of two or eight from conjugation and choices of exceptional position.

## 6. Suggested wording repairs

These clarifications make the steps easier to reproduce. None changes the certified constants.

- **B3.** Add “Differentiation is at a single face. Trace-norm convergence follows by differentiating the nonnegative dimension majorant on compact positive coupling intervals. The sector projections need only commute with the convolution and the gauge average.”
- **C8.** After the partial-trace inequality, specify the order of the column and row with the exclusive tensor factors, as in section 2 above. For the two-shared-link reversal, include the trace $18g$ and the two endpoint multiplicities with conjugation.
- **C10.** Replace the short order-preservation explanation by “The map on color is $X\mapsto(\operatorname{Tr}(X)I+X^T)/2$. Its Choi matrix is the symmetric projection, so the map remains positive after tensoring with the spatial identity.” This avoids an invalid generalization to partial transpose.
- **S7.** Add the displayed factorization of $W_j^*D^{-1}W_i$ above. State explicitly that zero-scale components are zero maps and that the metric is evaluated on the untouched paths only for the joint contact.
- **S8 and C6.** Specify that the denominator counts output multiplicity in weighted Cauchy–Schwarz and that any smaller certified gain below the higher-label price can be used. The equal-sign and unequal-sign cases must remain separate for S8.
