# Independent check of the adjacent reflection and channel arguments

## Verdict

At β = 6 I found no invalid sign, channel multiplicity, spectator extension or rounding direction in the additional inequalities of *What adjacent marks rule out*, pages 2–7, as represented in gram.py, extend.py and channels.py. This conclusion assumes the inherited Wilson transfer construction and prior rows. The review does not independently certify all inherited Star and Joint trials, the finite dual or either witness. I used the supplied PDF, whose extracted text agrees with the archived version, and the earlier proof chain in that archive.

An important caveat concerns completion. The upper forms replace unknown self-pairings with diagonal matrices. Passing them separately does not give a single positive joint matrix compatible with all projections. Likewise an output widened to a bin gives a test for that bin. Passing it does not ensure that the probability can be divided among its finer sectors as the original directed inequality requires.

## Reflections and signs

Write a projected temporal face weight as $v_R=d_R\lambda_R\chi_R$. Its convolution operator is $\lambda_R P_R$. In the cut trace the mass of any sector prescription $D$ is $\|XD\|_{HS}^2$. The ratio $v_R/v$ on a noncrossing face implements this sector in the gauge integral. It can be complex. Sector sums including all high labels are legitimate since $\sum d_R^2\lambda_R=v(1)<\infty$.

On either bond reflection fix both sets of crossing links to identity. Their endpoints form disjoint pairs even when $L=4$. Gauge invariance holds before this operation and the Haar changes of variables preserve the integral. Each crossing face becomes a kernel
$$
 \chi_R(hg^{-1})=\sum_{i,j}D_R(h)_{ij}\overline{D_R(g)_{ij}}.
$$
Either orientation and every subset of labels give a positive kernel with the corresponding nonnegative Fourier coefficients. A product of these kernels paired with one half-function and its reflected conjugate integrates to a sum of squares. A prescribed sign on a crossing face need not be summed with its dual.

* Bisecting the mark sends the far leg to the reverse of the starting leg in cyclic coordinates. Conjugation cancels that reversal. The four legs on each side can carry any common real test, including an indicator of a set of three-leg exterior patterns. This proves the leg and four-wing forms at fixed parallel patterns. Multiplying the weights on the vacant legs gives the count polynomial.
* Bisecting the two legs fixes each crossing leg label after reflection and charge conjugation. The mark maps to the reverse of the opposite, so equal cyclic signs are paired. An exterior parallel link oriented opposite to the mark maps to the reverse of the corresponding link oriented opposite to the new mark. Signed counts therefore transport without a further sign swap. The sites at $y=-1,0$ and $y=1,2$ stay in disjoint halves for $L=4$. All nine exterior bits on one side lie in that half, including the transverse links at $y=0$. The cube and positioned parallel forms likewise pair reflected copies with fixed crossing bits.
* For a site reflection, condition on the links of both fixed planes. Every restricted temporal plaquette lying in a plane is vacant, with weight one. All other plane plaquettes carry their original positive weight. The open half-integrals are conjugates. This permits the transverse wing, vacancy-subset and class tests. A generic prescribed nonvacant sector on a fixed plane would lack this justification.

For the transverse class test the off-diagonal is $B/4$ and the second diagonal is at most $C/2$, since the two placements of an opposite pair of exceptional wings are equiprobable and disjoint. Consequently $2\alpha^2 A-\alpha B+C\ge0$. At $\alpha=3/16$ multiplication by 128 gives $9A-24B+128C\ge0$.

For the adjacent reflection at fixed legs let $p_{uv}$ be the joint mass when both marks have label $i$ and their exterior states are $u,v$. It is symmetric. Replacing this block by the diagonal of its row sums increases every quadratic form by
$$
 \frac12\sum_{u,v}p_{uv}(s_u-s_v)^2.
$$
The other blocks are actual one-sided marginals or their transposes. This proves the upper forms of sizes 10, 23 and 513. For the arrow form a zero diagonal forces the corresponding cross mass to vanish. With a positive diagonal the stated Schur complement follows. The page 5 test uses $s_2=12$ and all other $s_k=0$, hence coefficients 24 and 144.

## Two opposite vacancies

Put $T=K^{-1/2}M_{\chi_3}K^{1/2}D$ and $T_{JK}=P_{JK}T$. The two nonvacant input sectors may equally well be the legs when their cyclic labels match. For $J\subset 3\otimes R$ the one-link sum over matrix entries of the projected norm operators commutes with left and right translations on the $R$ space. Its trace is $d_R d_J$, by taking orthonormal input entries $\sqrt{d_R}D_R$ and summing the squared entries of the $J$ block. Its scalar is therefore $d_J/d_R$. The two vacant Haar integrals contract the exceptional links independently, each with coefficient $1/3$. Including the four multipliers gives
$$
 T_{JK}^*T_{JK}=\frac{v_{RJ}v_{SK}}{t^2}D,
 \qquad v_{RJ}=\frac{d_J\lambda_R}{3d_R\lambda_J}.
$$
This calculation acts as identity on spectator links and allows entangled cut states. For inputs projected onto several leg labels at once, the same full sums of matrix entries intertwine independent left and right actions. They give zero cross blocks between inequivalent representations.

The pairing $\operatorname{Re}\operatorname{Tr}(X^*XT)$ is at least $3t s$ by axial reflection with the positive crossing kernel $(\chi_3-3t)v$. Cauchy–Schwarz on projected outputs gives
$$
 3t^2\sqrt{s}\le\sum_{J,K}\sqrt{v_{RJ}v_{SK}p_{JK}}.
$$
Zero source mass is automatic. Squaring with any positive weights summing to one proves the linear rows. Enlarging a target to a bin increases the right side, even when bins coincide.

For a sole positive input the weights $1/3,2/3$ give $9t^5 s\le p_-+(t/\lambda_6)p_6$. In the signed count the unwanted sources have one other positive or one higher spectator. Their full histograms admit two or one distinguished inputs. The outputs allow two choices of the negative link or one higher link. These multiplicities prove the signed obstruction without exchangeability of the directions.

A fixed parallel spectator event sums products of positive crossing kernels. A matched exterior indicator on the legs is a reflected product in the gauge integral and the same commuting projector in both input and output norms. This justifies the wing-conditioned comparisons. For the higher vacant-square outputs use $\chi_6+\chi_{\bar6}$, then Cauchy–Schwarz on its two disjoint outputs, and separately $\chi_8$. This gives $(72\lambda_6^6+64\lambda_8^6)s$. For $e=c=0$ with free legs first restrict both inputs to degree at most two. The two signs have disjoint marked outputs, each paying at least $9t^4/(\max m_R^+)^2>.0449$. Dropping all exterior conditions except the vacancy count from the discarded tail only enlarges the penalty.

For the rotated $.0512$ comparison, exchanging the marked direction and time leaves all projected parallel faces in the same slab. Charge conjugation restores their common reversed orientation even for a signed spectator event. The inserted square becomes the temporal face of one leg. Taking the smaller of the two directed ratios works in either orientation. A spectator projection on a leg would invalidate this particular rotation. The extra rows use it only for parallel spectators.

## Fixed-sign filter

For a positive exceptional input let $g_1$ and $g_2$ be the temporal and spatial relative transports based at its common crossing link. The raw reversed and symmetric kernels are
$$
 \tfrac12\left[\chi_3(g_1)\chi_3(g_2)\mp\chi_3(g_1g_2)\right].
$$
The singlet is $\chi_3(g_1g_2^*)/3$ and the adjoint is the product with the second trace conjugated less the singlet. They are projected tensor traces. For example $\operatorname{Tr}[\Pi_J(D_R(g_1)\otimes D_F(g_2))]$ is positive definite by $\Pi_J\succeq0$. A common link projection must be performed before setting that link to identity. The summand projector commutes with the common representation, which justifies this order.

Taking the temporal Fourier factor $\bar F$ selects one input sign. Integration against $3\bar F(g_1)$ sends $\operatorname{Tr}(g_1 A)$ to $A^T$. With the notation of Star (1)–(2), this gives the four ratios on $J\subset\bar F\otimes L$,
$$
 \mu_1=b_J/3,\quad
 \mu_3=(2r_++r_--3b_J-3H_J)/6,\quad
 \mu_6=(4r_+-r_-+3b_J+3H_J)/6,\quad
 \mu_8=r_--b_J/3.
$$
Here $H_J=C_J-C_L-4/3$ at six. The sign follows from the dual generator $-T_a^T$ in the transposed first factor of the differentiated Haar identity. Obtain the negative input by conjugation with the exterior prescription conjugated as well. Since the statement holds for every prescription, both signs hold at the same fixed event. There is no use of positivity under partial transposition.

For a fixed sign let $S$ be the source mass, $P_j$ the corresponding output mass and $I_j$ the integrated projected pairing before the isometry and transfer normalizations. The normalized map has factor $3/\sqrt{d_j}$ from integration of the three vacant links. Transferring the square roots contributes $t\sqrt{\lambda_j}$. Thus
$$
 3t\sqrt{\lambda_j/d_j}\ I_j\le\sqrt{SP_j}.
$$
For weights $w_j=b,1,k,k$ in order $1,3,6,8$, Star (3) gives
$$
 \sum_j w_j\lambda_j I_j\ge(t/3)S\sum_jw_jd_j\lambda_j.
$$
Applying Cauchy–Schwarz gives $\sum_jw_jP_j\ge t^4S\sum_jw_jd_j\lambda_j$. The first comparison of Star (3) gives the Young inequality by the same pairing bound and parameter $1/3$. These steps apply before summation over signs or positions.

The reversal and symmetric outputs carry the source sign on the other three links. The adjoint and singlet use the opposite sign. Widening the two higher targets separately at a fixed input preserves disjointness by these other signs. For the coarser wing law first sum over exact outputs at both source signs. The two symmetric representations differ from one another and from the adjoint. The two adjoint outputs have opposite signs on the other three links. Thus the union is charged at most once. The filter and Young weights in the implementation respect this distinction.

## Independent coefficient computation

Run **python3 -B fourier.py** in this directory. The standard-library script uses a Weyl alternant independent of the archived tensor walk. With $b_j=[x^j]\exp(x+x^{-1})$ and $\ell=(p+q,q,0)$, multiplying by the Weyl denominator and identifying exponent triples modulo $(1,1,1)$ gives
$$
 A_{p,q}=\sum_{h\in\mathbb Z}\det[b_{\ell_i-i+j+h}]_{i,j=1}^3.
$$
Truncating each univariate exponential through total order 108 leaves an absolute error at most $6\cdot6^{109}/(109!(1-6/110))$, from the six terms of the alternant and the exponential tail. All comparisons use rational endpoints. The script checks fundamental, symmetric-pair and adjoint positivity, 1,716 nontrivial filter blocks through degree 33, the analytic large-degree comparisons at 34, all four filter corners, the directed costs and the rotation truncation. For the large-degree filter use $\mu_3+\mu_6+\mu_8\ge D(D-1)/(3(D+1))$, by $r_++r_-\ge D$ and $d_L/d_J\le2(D+2)/(D+1)$.

At six the two minimum nontrivial filter gaps exceed .01115669 and .07918604. The rotation gain through degree 20 exceeds .05121345. For degrees 21–34 the discarded deficit uses $\Pr(R)\le d_R^2\lambda_R$. Beyond that, $r_R\le3(\nu_R+1)$ and the dimension-weighted exponential tail bound the second moment. The total error is below $7.022\times10^{-11}$. The log gives the remaining rounded comparisons, including the narrow two-sign fundamental margin above .10243032.
