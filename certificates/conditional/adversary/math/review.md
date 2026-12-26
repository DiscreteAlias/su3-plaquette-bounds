# Independent examination of the conditional cube

**Conclusion.** The bond reflections, signed conditioning, directed insertion, projected target costs and four-trial overlap survive the checks below. The proposed directed gain $0.2965D+0.2970D_H$ is valid. Its paired counterpart is $0.3634D+0.3429D_H$. Both work at each fixed exterior event and admit direct linear bounds in the stored leg masses. The higher trials below are additional options. I assign no numerical improvement to them. This review does not establish the older star estimates or a global optimum.

## Signs and fixed data

Use $x$ for the mark, $t$ for transfer and $r$ for the remaining cube axis. For a bond reflection condition on the links through both separating planes. At one endpoint of each use a gauge transformation setting it to identity. The endpoints are disjoint even at $L=4$. All plaquette factors are gauge invariant and the other links retain product Haar measure. A crossing label gives a positive kernel since
$$
\chi_R(uv^{-1})=\sum_{ab} R_{ab}(u)\overline{R_{ab}(v)}.
$$
Reversing the face replaces $R$ by its dual. Nonnegative character coefficients and products preserve the assertion, also for a single signed class. A matched pair of half-functions therefore gives a nonnegative integral. All calculations use fresh gauge changes in the original integral. Summing sectors converges absolutely by $\sum d_R^2\lambda_R=v(1)$.

Specify the two $xt$ marks and their six parallel neighbors. Every one crosses both the $x$ and the $t$ cut, with the same $x,t$ intervals. Each of the two reflections and the exchange of $x,t$ reverses every exterior orientation. Global charge conjugation compensates. Orient the central faces by the cube boundary, with the four transfer sides cyclic on their initial links. Under an improper cube motion these orientations all reverse as well. This proves the pair exchanges and the interchange of the two remaining pairs **at fixed exterior data**. In a reflection form, complex conjugation of the reflected test cancels the orientation reversal on the interior faces. Thus the prescribed classes match on the diagonal. All integrals are real by the Haar change of variables conjugating every link. Summing assignments to give histograms or two vacancy counts preserves every statement. Exterior leg flags have no such justification here.

Write $T(ab,cd)$ for the normalized six-face integral including the fixed data and let $*$ mean an intact weight. Hold either pair fixed and vary the other. The resulting matrix is positive semidefinite. One equal pair gives a nonnegative entry. An entry with two unequal pairs can be signed. In particular $T(00,ij)\ge0$ even for signed classes $i,j$ of the cap. Put
$$
p=T(00,**),\quad D_i=T(00,i*),\quad D=\sum_{i\ne0}D_i.
$$
Then $0\le D_H\le D\le p$. The 400 ordered histogram pairs with both marks vacant have 119 orbits under exchanging the two marked sides and simultaneous conjugation. The transverse reflection exchanging marks also exchanges the exterior triples and preserves the coarse cap classes after conjugation. Use both $D_F,D_H$ once per orbit, with $F=\{+,-\}$, but sum over **ordered** assignments for projections. The sum of each class over all 400 cells gives the corresponding signed tensor entry with pairs $(00),(00),(i*)$. Grouping by the two vacancy counts gives the same class in the seven-label law. With nonvacant fixed marks the first pair must record those same marks. Across representations the two descriptions are marginals of a single integral, so adding their totals would count it twice.

## A direct split bound

Partition all active labels $A$ into classes $i$. Use one specified leg for $S_i=T(0i,**)$ and put $O=T(AA,**)$. Define
$$
x_i=T(0i,00),\quad b_i=T(0i,AA),\quad c_i=T(0i,0A),\quad z_i=T(00,iA).
$$
All except $c_i$ are nonnegative by the diagonal test. Moreover $S_i=x_i+2c_i+b_i$, $c_i^2\le x_i b_i$, and $D_i=x_i+z_i$. With $z=\sum z_i$ and $b=\sum b_i$, the $AA$ slice gives $z+b\le\sqrt{zO}$.

For nonnegative gains $a_i$, $a=\min_i a_i$ and $R>0$,
$$
\boxed{\displaystyle
\sum_i a_iD_i\ \ge\ \sum_i\frac{a_iR}{a_i+R}S_i-\frac{R^2}{4(a+R)} O .}
$$
Indeed $(a_i+R)(a_i x_i+R b_i)\ge a_i R S_i$ by the first minor, while $R b-a z\le R\sqrt{zO}-(a+R)z$. Completing the square proves the display. For $a>0$ take $R=ak/(1-k)$ with $0<k<1$. This keeps the old coefficient $ak$ on the least expensive classes and raises it on the rest. At $k=0$ use the zero lower bound.

For $D_H$ alone choose $a_F=0,a_H=1,R=k/(1-k)$. The result is $D_H\ge k S_H-kO/[4(1-k)]$. A tighter version uses $O_{HH}=T(HH,**)$ and $b_H^2\le z T(HH,AA)\le zO_{HH}$. Therefore
$$
b_H\le\min(\sqrt{zO_{HH}},\sqrt{zO}-z)\le B_H,\qquad
 B_H=\begin{cases}
 \sqrt{O_{HH}}(\sqrt O-\sqrt{O_{HH}})&4O_{HH}\le O,\\
 O/4&4O_{HH}>O.
 \end{cases}
$$
The last bound maximizes over $\sqrt z$. Since $S_H\le(\sqrt{x_H}+\sqrt{b_H})^2$, this gives $D_H\ge(\sqrt{S_H}-\sqrt{B_H})_+^2$.

**A failed shortcut.** Replacing every $A$ by $H$ in the unsplit formula fails as a deduction from these slices. Take the symmetric tensor with $T(00,00)=T(00,FF)=T(FF,0H)=T(FF,HH)=1$, all exchanges included and everything else zero. Every slice is positive semidefinite. The only nondiagonal slice is $FF$, with a two by two block of ones on $0,H$. Yet $D_H=0,S_H=O_{HH}=1$. The opposite cap can be fundamental. The example concerns the slice relaxation only.

Two optional refinements preserve linearity. First, $z\ge 2uD-u^2p$ by testing the $00$ slice. For $\lambda,u\ge0$ replace $a_i$ on the right of the boxed bound by $a_i+2\lambda u$ and $a$ in its penalty by $a+2\lambda u-\lambda$, then subtract $\lambda u^2p$. Require the penalty denominator to remain positive. Second, for $r\ge0$ and $0<\mu<a+R$, increase $R$ to $R+r$ only in the $H$ source coefficient, decrease $a$ by $\mu$ in the penalty and subtract $r^2O_{HH}/(4\mu)$. This pays $r b_H$ using $r b_H\le\mu z+r^2O_{HH}/(4\mu)$.

## Directed comparison and overlap

Let $T$ now denote an insertion irrep of dimension $d$. For the cut operator $X=H^{1/2}K^{1/2}/\sqrt{\operatorname{Tr}(HK)}$ and source projector $E$, put $U=K^{-1/2}M_{\chi_T}K^{1/2}E$. The inverses cancel on unchanged links. For fixed central input labels the remaining fusion spaces are finite. Cyclicity gives the pairing $\operatorname{Tr}(X^*XU)=\operatorname{Tr}(H M_{\chi_T}K E)/\operatorname{Tr}(HK)$. The spatial weight on that cap remains intact. In $K_R(g,h)\propto\chi_R(gh^{-1})$ the initial sides run along $g$. Their outward closing cap runs against them. A directed $T$ output thus uses $\chi_{\bar T}$ on the outward cap. The sign-independent minima below work with either orientation.

Let $A_R=[\chi_R]\exp(\chi_3+\chi_{\bar3})$. At fixed cap label $R$ the ratio is $[\chi_R](\chi_{\bar T}\exp(\chi_3+\chi_{\bar3}))/A_R$. The vacuum ratio is $d\lambda_T$. If the other ratios in class $i$ are at least $d\lambda_T(1+a_i)$, subtracting these floors leaves a positive crossing kernel. With the legs vacant, reflection in $x$ gives a pairing at least $d\lambda_T(p+\sum a_i D_i)$.

For output $J\subset T\otimes R$ put
$$
w_{RJ}=\frac{N_{TR}^J d_J\lambda_R}{d\,d_R\lambda_J}.
$$
Here $N$ is the fusion multiplicity. On an input matrix-entry space, sum $M_{T_{ab}}^*P_J M_{T_{ab}}$ over $a,b$. It commutes with both left and right translation and is scalar. Its trace is $d_R N_{TR}^J d_J$ by summing the squared entries of the $J$ block of $T(g)\otimes R(g)$ with input normalization $\sqrt{d_R}$. Divide by $d_R^2$ for the scalar. Each of the two vacant legs supplies $1/d$ by Haar orthogonality and closes a separate color sum. The projected map has squared norm operator $w_{iJ}w_{jK}E/\lambda_T^2$ for parallel inputs $i,j$. No independence assumption enters. Hilbert–Schmidt Cauchy–Schwarz on each target therefore gives
$$
 d\lambda_T^2(p+\textstyle\sum a_iD_i)
 \le \sum_{J,K}\sqrt{p\,w_{iJ} w_{jK}P_{JK}} .
$$
Keep the targets for $T$ and $\bar T$ separate when averaging. Global conjugation lets the negative target be read as a positive target with **both** input labels and exterior histograms conjugated. For two vacant inputs the single target gives $P_{TTTT}\ge d^2\lambda_T^6[(2\ell-\ell^2)p+2\ell\sum a_iD_i]$ for $0\le\ell\le2$. Averaging the two squared bounds, or applying Cauchy to their mean, gives the paired rule. With nonvacant inputs use Young on every term. Round down only while the gain is nonnegative, then substitute its linear lower bound, then round final coefficients upwards on nonnegative columns.

For the four-trial overlap, $\sqrt{2}\Re\operatorname{Tr}(gA)$ has 18 equal Schmidt coefficients $1/\sqrt{18}$ in the two oriented sets of normalized matrix entries of the mark $g$ and the remainder product $A$. Two squares meet on the mark alone. Contracting the two insertion isometries there gives a permutation between the two remainder spans scaled by $1/18$, zero on their orthogonal complements. Restricting each trial to coherent remainder labels on the *other* square preserves its own right support. Each restricted squared norm is at most the joint mass of a vacant mark and one coherent remainder, by dropping the other vacancies. Hence the ordered cross cost is at most $G/18$ per pair and $12G/18$ in total.

## Spectral computation and tail proof

Run `python3 -B cap_check.py`. The calculation uses mixed moments of $x=\chi_3,y=\bar x$. The integral of $x^k y^l$ is the dot product of the multiplicities in the two pure powers. The hook formula on three-row partitions gives each multiplicity, with determinant columns removed to label the irrep. Jacobi–Trudi expresses every test character using the recurrence for complete functions with denominator $1-xz+yz^2-z^3$. All Taylor weights through order 60 use integers scaled by $60!$. Before scaling the positive tail in a plain coefficient is at most $6^{61}/[61!(1-6/62)]$. An insertion costs at most its dimension times that bound by total dimension. The checks cover degrees 1 to 21. The resulting lower increments are

| Insertion | Fundamental class | Degree at least two |
|---|---:|---:|
| Directed $3$ | .29659487 | .59433848 |
| Mean of $3,\bar3$ | .36340876 | .70634595 |
| Directed $6$ | .59433848 | 1.48345338 |
| Mean of $6,\bar6$ | .76031611 | 1.91550096 |
| $8$ | .70634595 | 1.76671852 |

For higher degrees use weights $m_R(k,l)/(k!l!)$ from mixed tensor powers. Here $k+l\ge22$. Raw coefficient ratios are weighted means. The factors for $3$, $3+\bar3$, $6+\bar6$, $8$ are respectively $k$, $k+l$, $k^2+l^2-2(k+l)$, $kl-1$. Conjugation handles the opposite direction. For $8$ the only deficits occur on the axes. Map $(0,l)$ to $(2,l-1)$ and use the reflected map on the other axis. Images are disjoint. For $3$ map small $k$ to $(k+4,l-2)$. Each replacement $\bar3\subset3\otimes3$ preserves or increases multiplicities.

For directed $6$, project two of the $k$ fundamental factors onto the symmetric square. Its numerator is the sum with factor $k(k-1)$ times the fraction of multiplicity on the symmetric pair. This factor is at least $h(k)=\max(0,2k(k-3)/3)$. Indeed twice the sum of all pair symmetrizers equals the total quadratic Casimir on those $k$ factors plus $2k(k-3)I/3$. With generators normalized by $\operatorname{tr}(T_aT_b)=\delta_{ab}/2$, this follows from $2\sum_a T_a\otimes T_a=\mathrm{swap}-I/3$ and the one-site Casimir $4/3$. Take the trace on the multiplicity space, where pair traces are equal by permutation. For deficits map $(k,l)$ to $(k+6,l-3)$. The factorial ratios for a shift $s$ are $k!l!/[(k+s)!(l-s/2)!]$. The script tests the minimum $l=22-k$ against the needed surplus. Images have disjoint first indices and none is a deficit.

The optional `check_extension.py` takes the directory containing `upgrade.py` as its argument. It independently constructs ordered keys and costs, verifies 119 cap orbits, two aggregate equations and the conditional matrices, and compares 8,352 synthetic directed and paired rows with varied weights. This is a generator check. It does not validate a particular dual multiplier list.
