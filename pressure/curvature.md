# A lower bound on the curvature of the Wilson pressure

Use the four-dimensional periodic setup and unnormalized Wilson weights of the [pressure comparison](pressure.md). For every even $L\ge4$ and every $6\le t\le6.4$, this calculation gives

$$
p_L''(t)=u_L'(t)>0.02846929061614 .
$$

This first estimate uses the elementary transfer argument and the vacuum character estimate at six. Given the stronger [conditional certificate at six](../beta6/README.md), the result improves to

$$
u_L'(t)>0.02917440848023,\qquad
p_L(6.4)-p_L(6)>0.19183232080514.
$$

This is a lower bound on the variance per plaquette of the total energy, so it does not control the upper susceptibility. The pressure increment falls short of 0.211108. An input $u_L(6)\ge0.5214$ would suffice by this method. That input is open.

## From the variance to local derivatives

Put $N=6L^4$, $F=\sum_p h(U_p)$ and $u=E F/N$ at coupling $t$. Use Hermitian generators $T_a$ of the fundamental representation with $\operatorname{Tr}T_a T_b=\delta_{ab}/2$. Let $D_i$ range over the eight infinitesimal left translations by $iT_a$ on every link, with $\Delta=\sum_iD_i^2$, $\Gamma(F,G)=\sum_iD_iF D_iG$ and $G=\Gamma(F,F)$. The Casimir gives $\Delta F=-cF$ with $c=16/3$ since every face contains four distinct links. The operator $\mathcal L=\Delta+t\Gamma(F,\cdot)$ satisfies $E[B\mathcal L A]=-E\Gamma(A,B)$ by integration by parts. In particular $EG/N=g=cu/t$.

The Casimir commutes with each $D_j$, so

$$
\Delta G=2\sum_{i,j}(D_iD_j F)^2-2cG.
$$

The derivatives in this formula are ordered, including both orders on the same link. Hence

$$
E(\mathcal L F)^2=cEG-t E\Gamma(F,G)
=2 E\sum_{i,j}(D_iD_jF)^2-cEG.
$$

By Cauchy–Schwarz applied to $F-EF$ and $\mathcal L F$,

$$
u_L'(t)=\operatorname{Var}(F)/N\ge
\frac{g^2}{E(\mathcal L F)^2/N}.
$$

We next upper-bound the denominator. All uses below have $u>0$, so the denominator is positive by $E[F\mathcal L F]=-Ng$.

## Reduction to two scalar moments and one spectral moment

Write $x+iy=\operatorname{Tr}U/3$ on a face. For a complex $3\times 3$ matrix $M$ put $s=\operatorname{Re}\operatorname{Tr}M/3$, $H=(M+M^\dagger)/2$, and define

$$
\mathcal G(M)=\sum_a(\operatorname{Im}\operatorname{Tr}T_a M/3)^2,\qquad
Q(M)=\sum_{a,b}(\operatorname{Re}\operatorname{Tr}T_a T_b M/3)^2 .
$$

The fundamental completeness rule $\sum_a(T_a)_{ij}(T_a)_{kl}=(\delta_{il}\delta_{jk}-\delta_{ij}\delta_{kl}/3)/2$ gives

$$
Q(M)=\tfrac29s^2+\tfrac5{216}\operatorname{Tr}(H-sI)^2+\tfrac34\mathcal G(M).
$$

For example, using $T_aT_b=\delta_{ab}I/6+(d_{abk}+if_{abk})T_k/2$ summed over $k$, the two tensor contractions over $a,b$ are $5\delta_{kl}/3$ and $3\delta_{kl}$. The cross contraction vanishes by symmetry. For a single $U$ the identity $\operatorname{Tr}U^2=(\operatorname{Tr}U)^2-2\overline{\operatorname{Tr}U}$ gives

$$
\operatorname{Tr}(H-xI)^2=\tfrac32[(1-x)^2-3y^2],\qquad
Q(U)=\frac{7+4x+5x^2-3y^2}{72}.
$$

For two distinct links the derivative pair vanishes unless the links share a face, which is then unique for $L\ge4$. The derivative on that face inserts two generators, with signs for reverse traversal. Transport through any segment conjugates a basis by a unitary and preserves the sum of squares. Thus the contribution for each ordered pair is $Q(U)$, with 12 such pairs per face.

For both derivatives on link $e$, orient each of its six incident faces to start with $e$ forward. The sum of their six based holonomies is $M_e$. The contribution is $Q(M_e)$, and $\sum_e \mathcal G(M_e)=G$. By the squared norm estimate for six summands,

$$
E\operatorname{Tr}(H_e-s_e I)^2\le54 E[(1-x)^2-3y^2].
$$

Take the direction of $e$ as time. The six faces correspond to six distinct spatial links on one slice. Their projectors give a positive joint law via [the slab state](pressure.md) at coupling $t$. Write $E_*$ for this expectation and $m_r=c_r'/c_r$, $M_{j,r}=c_r^{(j)}/c_r$ for the character coefficients $c_r(t)$ of $\exp(th)$. Differentiating one face coupling gives $E_*m_r=u$, and repeating gives $E_*M_{j,r}=E x^j$. For two distinct incident faces, separate derivatives give $E x_p x_q=E_*m_{r_p}m_{r_q}\le E_*m_r^2$ by equal marginals. All derivatives of the character expansion are absolutely summable. In particular $m_r^2\le M_{2,r}+m_r/t$ by the Taylor variance below.

Thus $E s_e^2\le6 E x^2+30 E_*m_r^2$. Combining these estimates with $2N/3$ links and $12N$ ordered mixed pairs,

$$
\begin{aligned}
E(\mathcal L F)^2/N
&=24 E Q(U)+\tfrac43 E Q(M_e)-cg\\
&\le 4-2u+14W-\tfrac{23}{6}g,\\
W&=\frac{23 E x^2+40 E_*m_r^2-27 E y^2}{63}.
\end{aligned}
$$

## A spectral supporting line over the entire interval

Write $Y_r=[\exp(th)y^2]_r/c_r$. Since $x^2+y^2=\chi_3\chi_{\bar3}/9$, one has $Y_r=\sum_s c_s/(9c_r)-M_{2,r}$ with the sum over constituents of $r\otimes3\otimes\bar3$ counting multiplicities. Hence $Y_r\ge-M_{2,r}$ and $E_*Y_r=E y^2$. Put

$$
P(x)=(1-x)(x-3/20)^4=\sum_{j=0}^5P_j x^j,\qquad
A=-0.547,\quad B=1.78,\quad C=0.055,\quad f=2/3.
$$

For every label the spectral estimate is

$$
\frac{23M_{2,r}+40m_r^2-27Y_r}{63}
+f\sum_j P_j M_{j,r}\ \le\ A+B m_r-C(t-6).
$$

The polynomial term may have either sign at a label. Its expectation is nonnegative since $x\le1$. This yields $W\le A+B u-C(t-6)$.

**High labels.** Let $n$ be the sum of the Dynkin labels. The Taylor terms of $c_r(t)$ divided by $c_r(t)$ give a random order $J\ge n$. Thus $M_{j,r}=E[(J)_j]/t^j$ with falling factorials. For $n\ge17$, $M_{j+1,r}\ge(n-j)M_{j,r}/6.4$ for $0\le j<5$, and $m_r^2\le M_{2,r}+m_r/t$. In the difference of right and left sides use these and $Y_r\ge-M_{2,r}$. The fourth and fifth order terms together have lower bound $f[(n-4)/6.4-P_4]M_{4,r}$. This and $-fP_3 M_{3,r}$ are nonnegative. Lowering both to second order covers $(1+fP_2+3/7)M_{2,r}$. The remaining terms have lower bound

$$
 A-0.4C-fP_0+(B-40/(63\cdot 6)-fP_1)n/6.4>0 .
$$

The checker evaluates these comparisons at 17, where the lower coefficients are smallest.

**Finite labels.** Multiply the difference by $c_r^2$ and use $t=6+(2/5)s$ with $0\le s\le1$. Write $a_{r,k}$ for the multiplicity in $(3\oplus\bar3)^{\otimes k}$. For $0\le j\le5$ replace $c_r^{(j)}(t)$ by

$$
 \sum_{l=0}^{26}\frac{((2/5)s)^l}{l!}
 \sum_{k=0}^{84}\frac{a_{r,k+j+l}}{6^{j+l} k!}.
$$

Since $a_{r,k}\le6^k$, the error per derivative is at most

$$
 \epsilon=3\frac{6^{85}}{85!}\frac1{1-6/86}
 +3^7\frac{(2/5)^{27}}{27!}.
$$

Use $\exp(0.4)<3$ for the omitted inner terms and the Taylor remainder with every derivative bounded by $\exp(6.4)<3^7$. Each product error is at most $2\cdot3^7\epsilon$. The sum of absolute product coefficients is at most $|A|+B+0.4C+1+6/7+f\sum_j|P_j|$, counting at most nine neighbors in the product with $\chi_3\chi_{\bar3}$. The total error is below $10^{-26}$. For the resulting polynomial $\sum_j g_j s^j$ of degree at most $D=53$, the degree-$D$ Bernstein coefficients are $\sum_{j\le k}g_j\binom{k}{j}/\binom{D}{j}$. Each exceeds $10^{-21}$ for all 153 labels with $n<17$. Nonnegative Bernstein basis functions sum to one, so this survives everywhere on the interval after accounting for error.

## Integrating the curvature

For each subinterval $[r,r+\eta]$ of the equal partition into 2,048 steps put

$$
a=4+14(A-C(r-6)),\qquad b=-2+14B-\frac{23c}{6(r+\eta)} .
$$

The upper estimate on the denominator gives $u_L'\ge(cu/(r+\eta))^2/(a+bu)$ throughout the step. For a lower input $v\le u_L(r)$, the checker verifies $b>0$, $a+bv>0$ and $2a+bv>0$. Hence the right side is increasing on $[v,1]$, and $u_L$ is nondecreasing by convexity of $p_L$. Evaluate the right side at $v$ and round down to a multiple $q$ of $10^{-18}$. The next lower input is $v+\eta q$, with pressure increase at least $\eta v+\eta^2q/2$.

The initial input $0.42253173964998$ uses the single-label lower check of $m_r$ at six in [pressure.py](pressure.py), so $u_L(6)=E_*m_r$ exceeds it. The other runs use the conditional estimate and a hypothetical stronger input, respectively. Run the following in this directory for all spectral and integration checks. The proof of the transfer and differential identities is analytic.

~~~sh
python3 -I -B -S curvature.py
~~~

