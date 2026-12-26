# Independent check of the transfer argument and cube rows

**Verdict.** I found no invalid inequality on pages 2–4 at $\beta=6$ for an even periodic four-dimensional hypercube with $L\ge4$. My independent rational calculation gives $q>0.1963257507036$ and $u_L(6)>0.45267790$. All 224 primitive rows match the formulas coefficient by coefficient, both before and after the specified symmetry reduction. This checks the local inequalities and their stated coordinate convention. It establishes no optimum for a larger program or compatibility with a different column map.

## Reflection and the fifth face

Take the bond-reflection planes at $x=1/2$ and $x=L/2+1/2$. The four endpoint layers $0,1,L/2,L/2+1$ are distinct, including at $L=4$. Condition on the normal links across both interfaces. At one end of each such link use a site gauge transformation setting that link to the identity. Those choices do not conflict, and the resulting change of variables on all other links preserves product Haar measure. The remaining integrand is independent of the conditioned links. This uses gauge invariance of the modified plaquette factors.

A crossing factor has kernel $f(gh^{-1})$ in paired tangent links, up to reversing orientation. For a character this kernel is a sum of products $R_{ab}(g)\overline{R_{ab}(h)}$. Reversal just replaces $R$ by its dual. Nonnegative sums and pointwise products preserve positivity, even for a single non-real character. Interior weights occur in mirror pairs. No pointwise sign assumption on $v-1$ is needed.

Reflect along the normal to the $j$ pair. The $j$ faces lie in the two interiors. The other four faces cross, even for an asymmetric assignment on the $i$ pair. Arbitrary matched real linear combinations of $V,A$ on the two interior faces give the claimed two-by-two positive semidefinite matrix. Reflecting instead along the normal to the permanently vacant pair makes both variable pairs crossings, proving nonnegativity of each $T_{ij}$. The face counts give

$$
p=r+2x+z,\quad S=x+2c_1+b,\quad O=z+2b+d,\quad D=x+z.
$$

In particular $p-D=r+x\ge0$. The two minors give $c_1\le\sqrt{xb}$ and $z+b\le\sqrt{zO}$. The gaps in the two scalar square completions are $((1-k)\sqrt{x}-k\sqrt b)^2/(1-k)$ and $(\sqrt z-k\sqrt O/2)^2/(1-k)$. Hence $D\ge kS-k^2O/[4(1-k)]$. For $S,O>0$ choose $k=1-\sqrt{O/(O+4S)}$. If $S=0$ the bound is zero, and if $O=0$ the limit gives $D\ge S$.

## Character charge and the cut measure

In the character expansion of $e^{\beta h}$ the coefficient of $\chi_R$ is $A_R=\sum_n m_R(n)(\beta/6)^n/n!$. The fundamental and dual tensor rules change total Dynkin degree by at most one, and every degree-$d$ highest weight occurs by order $d$. Thus $A_R>0$ and $\nu_R=\beta A'_R/A_R\ge d$ at six. The table below gives lower decimal truncations, with the upper endpoint less than one unit of the last place above each displayed number. Dual pairs coincide.

| Dynkin label | $\nu_R$ |
|---|---:|
| $(0,0)$ | 2.535190437899900808 |
| $(1,0)$ | 3.456500871468495792 |
| $(1,1)$ | 4.325911941283276739 |
| $(2,0)$ | 4.462736589451517617 |
| $(2,1)$ | 5.291877162790539140 |
| $(3,0)$ | 5.511901009857604749 |

Since $\lambda_R=A_R/(d_R A_0)$, $\lambda_F=\lambda_{\bar F}=t$ and $\lambda'_R/\lambda_R=(\nu_R-\nu_0)/6$. The least nontrivial logarithmic derivative is $\delta=t'/t>0$. The vacuum derivative vanishes. In particular $(h-t)v-\delta A$ has nonnegative character coefficients. Reflecting along a cap direction puts this kernel on the crossing, with two crossing vacancies and a mirrored pair of interior vacancies. This proves $W\ge tp+\delta D$.

For a slice configuration $g$ and its neighbor $h'$ the temporal links act as a vertex gauge transformation on $h'$. Integration gives $KP$. Gauge invariance gives $[P,M]=[P,K]=0$ and each sector projection $E$ obeys $[P,E]=[K,E]=0$. No commutation of $M$ and $E$ is assumed. Cyclically writing the partition function as $Z=\operatorname{Tr}(HK)$ yields the stated positive $H$. In particular $H$ contains one full spatial weight at each endpoint of the chosen cut. Bounded multiplication on a finite lattice is harmless here. The single-link trace and the absolute derivative traces are controlled by the convergent series with terms $(1+n)6^n/n!$, using $\sum_R d_R m_R(n)=6^n$.

For any joint sector $E$ the mass is $\operatorname{Tr}(HKE)/Z=\|XE\|_{\rm HS}^2$. These masses are nonnegative and sum to one. Differentiating only one normalized temporal factor gives $u_L-t=\mathbb E[\lambda'_R/\lambda_R]$, whence $y\ge q$. The transitive square symmetries give $4q=s+2o+2a+3h_3+4f$, $S=s/4$ and $O=o/2$.

## Rotating the cut

Let $Q$ delete the two crossing sides after rotation and $N$ multiply by the reciprocal of the single spatial plaquette weight on one slice. The two deleted interior faces are its copies on adjacent slices. The required operators are

$$
X_Q=H^{1/2}K^{1/2}Q/\sqrt Z,\qquad
Y=H^{1/2}NK^{1/2}Q/\sqrt Z .
$$

The placement of $N$ matters. It need not commute with $K$ or $Q$. Cycling the trace gives the following numerators in order.

$$
Z\|Y\|^2=\operatorname{Tr}(HN KQ N),\quad
Z\langle Y,X_Q\rangle=\operatorname{Tr}(HKQ N),\quad
Z\|X_Q\|^2=\operatorname{Tr}(HKQ).
$$

There are two, one and zero interior deletions. For the mixed term a single remaining interior face expands as $V+A$, yielding $p+S$. The two crossing caps have their original weights. Splitting by vacancy or activity on one cap gives the full count.

| Quantity | Total | Cap vacant | Cap active |
|---|---:|---:|---:|
| $\lVert Y\rVert^2$ | $p$ | $p-D$ | $D$ |
| $\lVert X_Q\rVert^2$ | $p+2S+O$ | $p+S$ | $S+O$ |

For example the second vacancy entry fixes the $Q$ pair and one cap vacant. Permuting the remaining two pairs gives the same three vacancies as in the mixed term. Orthogonality of the two cap projections gives $p+S\le\sqrt{(p-D)(p+S)}+\sqrt{D(S+O)}$. Applying Young's inequality separately to the two terms gives exactly $R\ge0$.

## Trial insertion and signed overlap

On the four square links, $E_i M_{\phi_i}=|1\rangle\langle\phi_i|$, with identity on the complement. The product of the four Haar variables is Haar, and $\int\chi_F^2=0$, $\int|\chi_F|^2=1$ give $\|\phi_i\|=1$. Thus $\|B_i\|^2=p$. In cyclic link orientations $\phi_i$ has only the all-fundamental and all-dual words. When a stored link runs against the cycle its label must first be dualized.

On the vacuum square input, $K^{1/2}M_{\phi_i}E_i=t^2 M_{\phi_i}E_iK^{1/2}$ because all four outgoing labels on the square have eigenvalue $t$ and the exterior is unchanged. Consequently

$$
\langle B_i,X\rangle
=Z^{-1}\operatorname{Tr}(H K^{1/2}M_{\phi_i}E_iK^{1/2})
=t^2 Z^{-1}\operatorname{Tr}(H M_{\phi_i}E_iK)
=3\sqrt2\,t^2W.
$$

The four sides are vacant and the endpoint spatial weight on the cap is still present. This gives $\sqrt w(p+\rho D)$ as a lower bound. The distance to $\ell\sqrt w B_i$ with $X$ restricted on the right to the two coherent words proves $f_c\ge B$.

For different incident squares write $e$ for their common edge and $I,J$ for their disjoint three-link remainders. Let $P_I,P_J$ project to the two coherent signs on each remainder. Since $B_i=B_iP_I$ and $B_j=B_jP_J$, cyclicity gives

$$
\langle B_i,B_j\rangle=\langle B_iP_J,B_jP_I\rangle,\qquad
\|B_iP_J\|^2=\|XE_iP_J\|^2\le G.
$$

The last event requires all of $e,I$ vacant and $J$ coherent. Dropping the $I$ condition yields $G$. The other restricted norm is bounded in the same way. Using mere activity on each remainder gives the unsigned cost $h_3/4$.

The stronger factor follows from the right supports. For shared link $g$ and oriented remainder product $A'$, expand $\sqrt2\Re\operatorname{Tr}(g A')$ in the orthonormal entries $\sqrt3 g_{ab},\sqrt3\overline{g_{ab}}$ and the corresponding entries of $A'$. There are 18 equal coefficients $1/\sqrt{18}$. Inverting $g$ permutes the shared basis. Write $J_i$ for the isometry inserting $\phi_i$ on $e,I$ with identity on $J$ and all other links, and similarly for $J_j$. On the two 18-dimensional remainder spans, $J_i^*J_j$ is a basis permutation divided by 18, zero off the input span, tensored with identity on the exterior. Hence the right support projections $\Pi_i=J_iJ_i^*$ obey $\|\Pi_i\Pi_j\|=1/18$. The restrictions $B_iP_J$ and $B_jP_I$ retain these respective supports. Writing $U=B_iP_J$ and $V'=B_jP_I$ makes the resulting estimate explicit.

$$
|\langle U,V'\rangle|
=|\operatorname{Tr}(U\Pi_i\Pi_j(V')^*)|
\le\|U\|_{\rm HS}\|\Pi_i\Pi_j\|\|V'\|_{\rm HS}
\le G/18.
$$

The squared distance with all four trials uses 12 ordered overlaps. It gives $q_F\ge4B-(2/3)w\ell^2 G$ and, with the unsigned restrictions, $q\ge4B-3w\ell^2 h_3$.

## Numerical and row checks

I used the Weyl alternant $\det(x_i^{3-j})$ with $xyz=1$, multiplied successively by $x+y+z+x^{-1}+y^{-1}+z^{-1}$. The coefficient at $(p+q+2,q+1)$ in the two remaining Laurent variables is the multiplicity for $(p,q)$. This avoids the source's highest-weight walk. At order 80 both majorants beyond the cutoff have ratio below $1/10$, so the tails for $A_R$ and $6A'_R$ are bounded by $(10/9)6^{81}/81!$ and 81 times that amount. The order-60 partial sums also match every supplied low-degree sum.

| Quantity | Lower decimal truncation |
|---|---:|
| $t$ | 0.422531739649983468 |
| $\delta$ | 0.153551738928099163 |
| $w$ | 0.102430320502142681 |
| $\rho$ | 0.363408767955037509 |
| $72t^6$ | 0.409721282008570726 |
| $t+72t^5t'$ | 0.485445154978249613 |

The separate scalar calculation rounded $w,\rho$ outwards at 20 places and formed the residual coefficients directly. The seven vertex lower truncations agree with the supplied output at 14 places. The minimum occurs at $p=1,D=0$, giving a lower expression above $0.19632575070367$ and $t+\delta q>0.45267790006689$. For the separation point the cap Cauchy inequality holds, and maximizing the square trial over all real scales gives $w(p+\rho D)^2/p<f$. Since $h_3=0$ and $q=4f=49/250$, the mark comparison follows. The new row equals $-5057/687500$.

All five choices of $v_0$ exceed $u$, so the rotated inequality supplies a lower bound on $D$. With any proposed lower bound $d$, including a negative one, the safe rounding chain is $w\rho D\ge L_{\rm low}R_{\rm low}D\ge L_{\rm low}R_{\rm low}d$. It uses $D\ge0$ before substitution. The loss uses the upper endpoint of $w$. The 16 bounds, seven scales and two trial types give 224 distinct inequalities. The independent event enumeration included all four $k$ values and compared every integer entry, including omitted zeros and the row sign, on both 9,604 ordered indices and 2,888 symmetry representatives. Each representative stores the probability of one ordered event. Using a total orbit mass would require division by its orbit size.

**Suggested hardening.** The source checks a slightly weaker $q$ threshold than the one printed in the note. Adding the exact assertion for $0.1963257507036$ would protect the last displayed digits. The independent check already enforces it. The operator placements and the restricted right-support proof above would also remove ambiguity in a longer presentation.

## Reproduction

From the workspace root, with Python 3.10 or later and assertions enabled, run

~~~sh
python3 -B fresh/transfer/check_transfer.py next
~~~

Omit the final argument for a standalone calculation. With the argument supplied, the script additionally imports the checked modules and compares the results. All arithmetic is rational. The script tests finite geometry and index bookkeeping. The general reflection and operator arguments above are analytic.
