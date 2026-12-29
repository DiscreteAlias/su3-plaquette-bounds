# Two adjacent plaquettes and both ends of the temporal slab

This audit assumes the isotropic Wilson measure at $\beta=32/5$ on the even periodic four-dimensional cube with $L\ge4$, Haar probability, and the transfer normalization of the earlier slab audit. The new binary inequalities use the previously established facts $g_S\ge1$ for nontrivial representations, and $G_S^\pm\ge0.15344$ for each directed gap. Definitions are given in Section 3. The test code checks local geometry, arithmetic and row construction. It does not verify a global optimizer or the earlier infinite spectral arguments.

## 1. Which reflected tests can share a state

Let $x$ be the common edge direction. Each outer path goes from the tail of $e$ to its head via one of $\pm y,\pm z$. Use $K$ for the product of temporal convolutions, $H$ for the complementary positive slab and $Z_{\rm lat}=\operatorname{Tr}(HK)$. Write $E$ for a projection on untouched exterior links. The physical seven-link state at this event is
$$
 R_7=Z_{\rm lat}^{-1}\operatorname{Tr}_{\rm out}
 (E K^{1/2}H K^{1/2} E).
$$
It is positive and generally subnormalized. Its square reductions are
$R_{eA}=\operatorname{Tr}_B R_7$ and $R_{eB}=\operatorname{Tr}_A R_7$.
For example, $\operatorname{Tr}(R_{eA}T)=\operatorname{Tr}[R_7(T\otimes I_B)]$ for every square observable $T$, including signed transitions and all spectator representations. A block restriction to low spectator labels alone computes a subnormalized contribution. Omitted sectors require an explicit remainder. The unconditional square state is identical after matching its links by a spatial isometry in any placement. A marked square state has that equality only if the same isometry transports the exterior event too, or if the differing marks have been summed out. Physical equalities are operator equalities in a common link basis.

For an insertion $M$ and word $w$, put $T_{fw}=\Pi_f M\Pi_w$ and $\Lambda_w=\prod_{j\in w}\lambda_{w_j}$. The multiplication matrix in the signed state gives the bare amplitude with factor $\sqrt{\Lambda_w/\Lambda_f}$. Exterior factors cancel by moving both square roots of $K$ against the projectors. This works for any finite character product. If an exterior is a union of word events, distinct events give zero cross terms for insertions on the retained links.

Reflect in the $x$ bonds by $x\mapsto1-x$. Each of the three $x$-directed links of the two squares crosses the reflection plane. Every such crossing may have a fixed signed input. The insertion comparisons require the complete image on transverse links. For the two squares the reflection matrix is indexed by the **pair** of right arm labels and the **pair** of left arm labels in reversed cyclic orientation. It gives a scalar lower bound for equal pairs or a quadratic form on a common test vector. This includes either straight or bent placement. The second bond plane of the periodic lattice is essential. Its crossing endpoints and those of the first plane are disjoint for $L\ge4$.

For the $+y$ square, reflection $y\mapsto1-y$ now fixes its two $y$ crossings and pairs the $x$ marks. In the straight pair the other path has $y$ in $\{0,-1\}$, with reflected $y$ in $\{1,2\}$. In the bent pair the other path has $y=0$ and its reflection has $y=1$. Neither copy coincides at $L=4$. Thus the other path generally belongs to one half only. The second reflection comparison holds on the square partial trace with no asymmetric conditioning, or with appropriate reflected exterior tests. Imposing it separately on each unpaired spectator word has no justification from reflection positivity. Fixed parallel marks also have to be checked for the direction in use. Their admissibility across the first cut alone gives no such conclusion for the second. For a bent pair, identifying $y$ and $z$ by permutation gives a lattice symmetry, while the would-be second diagonal mirror at $y-z=L/2$ is shifted tangentially. The site factorization for a straight pair cannot be deduced for a bent pair this way.

There is a small positive lift of the one-sided data. Introduce the reflected spectator $B'$ and a disjoint partition $q'$ of its words. Measuring this partition and tracing over $B'$ gives positive operators $R_7^{q'}$ summing to $R_7$. Their measured square operators
$$
 R_4[q,q']=\operatorname{Tr}_B(\Pi_q R_7^{q'}\Pi_q)
$$
have row sums fixed by $R_7$, exchange under reflection and conjugation, and support the second reflection forms on the enlarged half indices $(e,q),(c,q')$. A cheaper necessary relaxation keeps only these positive four-link blocks and their row sums, exchange and second reflection forms. With two bins and a symmetric untouched exterior, one block and the row sums fix the other three. These are necessary tests. A compatible extension on the complete lattice has not been deduced from them.

## 2. A tensor with four reflected labels

Focus on a single square with the cyclic directions $+x,+y,-x,-y$, and the transfer cut between times 0 and 1. Fix the two $x$ mark inputs $i,j$ and an exterior event consisting only of parallel $x$-time face labels on that same unit interval in both $x$ and time. This includes the two triples of parallel neighbors in the count, mask and signed-histogram tables. Their ordered labels can be unequal. Keep all four of the remaining faces of that elementary cube. Each chosen label $S$ replaces its Wilson factor $v$ by $d_S\lambda_S\chi_S$ in the following orientation.

| Index | Face | Ordered positive traversal from a suitable corner |
|---|---|---|
| $a$ | temporal arm at $x=1$ | $+y,+t,-y,-t$ |
| $b$ | temporal arm at $x=0$ | $-y,+t,+y,-t$ |
| $s$ | spatial square at time 0 | $+y,+x,-y,-x$ |
| $l$ | spatial square at time 1 | $+x,+y,-x,-y$ |

Here $t$ in a traversal means the coordinate of time. Elsewhere $t=\lambda_3$. Let $A_{ab;sl}$ be the real part of this modified integral divided by the unchanged partition function. No positivity of arbitrary character products is assumed.

* At fixed $s,l$, the matrix on $a,b$ is positive semidefinite. To see this, restore the gauge average and fix the links crossing both $x$ mirrors to identity by independent endpoint gauges. Each changed spatial face on either end of the slab becomes a positive scalar character kernel, since either orientation gives a sum of matrix coefficient outer products with positive weight. The parallel marked faces also give positive crossing kernels. Other crossing Wilson factors have nonnegative character coefficients. On the halves the two temporal arm insertions in the stated orientations are reflected conjugates. Testing by a vector and its conjugate gives the required nonnegative form. Taking the real part restricts the statement to real vectors. The same proof works with extra parallel labels at fixed values and extends by addition to disjoint unions. The time endpoints are distinct.
* The $x$ bond reflection and charge conjugation exchange $a,b$. Time bond reflection and charge conjugation exchange $s,l$. Exchanging $x$ with time and charge conjugating sends $(a,b,s,l)$ to $(l,s,b,a)$. Indeed every directed face in the table goes to the reverse traversal of its indicated partner, up to a cyclic shift. Every fixed $x$-time face maps to its own reverse. These operations are symmetries because the measure is isotropic on the periodic hypercube. Thus $A$ is symmetric within each pair and under exchange of the pairs.
* Summing $s,l$ restores the actual arm input probabilities $P_{ab}$. Coarsen all four indices by the same map to vacuum $0$ and occupied $1$. The matrix assertion survives by congruence on $a,b$ and summation over $s,l$. Absolute convergence follows from the absolutely summable Wilson character series, also after the trace insertions used below. Keeping an extra arm input fixed without its exchanged spatial mark need not respect the last symmetry.

Use $q=P_{00}$, $r=P_{01}$ in **one order**, $d=P_{11}$. The six symmetric tensor entries are
$$
 X=A_{00;00},\quad Y=A_{00;01},\quad Z=A_{00;11},\quad
 W=A_{01;01},\quad V=A_{01;11},\quad U=A_{11;11}.
$$
In particular
$$
 \begin{pmatrix}X&Y\\Y&Z\end{pmatrix},
 \quad\begin{pmatrix}Y&W\\W&V\end{pmatrix},
 \quad\begin{pmatrix}Z&V\\V&U\end{pmatrix}\succeq0,\qquad
 (q,r,d)=(X+2Y+Z,Y+2W+V,Z+2V+U).
$$
Only $W$ can be negative. Put $M=Y+Z$. This is the occupied mass of one spatial face with both arm inputs vacant. The second spatial face is summed.

### Linear supports with no hidden variables

For any $b\ge0$, $u\ge1$ and $v,\gamma>0$ define
$$
 h=u-1,\qquad k=uv,\qquad
 L=\frac{k}{1+v},\qquad C=\frac{h+\gamma k}{4(1+b+h+k)}.
$$
Then
$$
 \boxed{M+bZ\ \ge\ Lr-C(hq+kd/\gamma).} \tag{1}
$$
In fact $W^2\le YV$ implies $Lr\le uY+kV$ by $2\sqrt{YV}\le Y/v+vV$. The other two positive matrices imply $(Y+Z)^2\le qZ$ and $(V+Z)^2\le dZ$. Subtracting $Y+(1+b)Z$ gives at most
$$
 (h\sqrt q+k\sqrt d)\sqrt Z-(1+b+h+k)Z
 \le\frac{(h\sqrt q+k\sqrt d)^2}{4(1+b+h+k)}.
$$
Cauchy gives the final linear bound in (1). This proof includes $Z=0$. Taking $u=1,v=1/a$ gives
$$
 M+bZ\ge\frac{r}{1+a}-\frac{d}{4a(1+a(1+b))},\qquad a>0.
$$
For $b=0$ this implies $M\ge(\sqrt{d+4r}-\sqrt d)^2/4$ by optimizing over $a$ and using limits at the endpoints. The general support also accounts for the constraint from $q$.

## 3. The signed state measures the two ends

For the same word and untouched exterior define the finite-rank map
$$
 U_i=\sum_f\sqrt{\Lambda_w/\Lambda_f}\ \Pi_f M_i\Pi_w.
$$
An insertion on each end gives the exact identity
$$
 Z_{\rm lat}^{-1}\operatorname{Tr}(H M_i E\Pi_w K M_j^*)=
 \operatorname{Tr}(R U_iU_j^*).
$$
Indeed, for outputs $f,h$ the central $K$ contributes $\Lambda_w$, while in the signed state the two outside half convolutions contribute $\sqrt{\Lambda_f\Lambda_h}$. The exterior factors agree. Choosing one insertion equal to the identity recovers the one-end formula.

For either square in the pair and either orientation, take $M_i$ to be an unnormalized fundamental trace. At matching transverse labels, the matrix with entries
$$
 \operatorname{Re}\operatorname{Tr}\big[R(U_i-3t\Pi_w)(U_j-3t\Pi_w)^*\big]
$$
has every entry nonnegative. Indeed the centered crossing kernels at the distinct time endpoints are positive by the directed Fourier gap. Their product and the remaining crossing factors are positive kernels. This works also as a quadratic form on the paired transverse indices. Ordinary Gram positivity alone would not give the off-diagonal signs. This observation does not require the space-time exchange of Section 2.

For the one-end scalar comparisons let $C^\pm$ be the complete output sum for the bare insertion multiplied by $t$. Put $\alpha_S=d_S\lambda_S$, $B_S=c\alpha_S$, $t=(\log c)'$, $\delta=t'/t$ and
$$
 g_S=\frac{B'_S/B_S-t}{\delta},\qquad
 G_S^\pm=t\left(\frac{[\chi_S](\chi_\pm v)}{\alpha_S}-3t\right).
$$
The mean of the two gaps is $3t'g_S$. This follows from $h_{\rm W}=(\chi_++\chi_-)/6$ and differentiation of the unnormalized single-plaquette coefficients. Here $g_0=0$ and $g_S\ge1$ for every nonsinglet. For the two fundamentals equality holds. The remaining labels are covered by the low-charge and tail bounds in the inherited single-plaquette reduction. With both arms vacant, $A_{00;sl}\ge0$ before coarsening. The directed gap for the first spatial index uses its dual in the table. Thus
$$
 C^\pm\ge3t^2q+0.15344 M,\qquad
 C^++C^-\ge6t^2q+6t'M. \tag{2}
$$
All marks are allowed. The directed constant is the conservative minimum in the earlier space-time rotation audit. The mean inequality needs only the lower energy charges.

### Stronger population comparison at vacant marks

When $i=j=0$ as well, the source is the vacuum vector on the square. The normalized image
$f=(\chi_++\chi_-)/\sqrt2$ has squared norm one by Haar integration over the square holonomy. Its two components are orthogonal. Their common output spectral product is $t^4$. The two-end formula therefore has right side $t^{-4}\langle f,Rf\rangle$. In the integral the multiplier is $3\sqrt2\,h_{\rm W}$ on each end. Relative to the Wilson coefficient the ratio at $S$ is $3\sqrt2(t+\delta g_S)$. With $\eta=t'/t^2$ this gives
$$
 \boxed{\langle f,Rf\rangle
 =18t^6\sum_{s,l}(1+\eta g_s)(1+\eta g_l)A_{00;sl}
 \ \ge\ 18t^6(q+2\eta M+\eta^2 Z).} \tag{3}
$$
Both signs are included coherently. The sum of the two monochromatic output word probabilities bounds this ray population above, since $f$ belongs to their direct sum. Equation (1) applies with $b=\eta/2$. If other arms are fixed on a matched reflection test but not preserved by space-time exchange, the baseline $18t^6q$ still holds. The strengthening via (1) then requires a separate symmetry argument.

### Occupied marks

For resolved $i,j$ the same vacant-arm insertion estimates used in the previous allocation problem apply. If $A\subset 3\otimes i$, $B\subset 3\otimes j$, let
$$
 W_{ij,AB}=\frac{d_A\lambda_i}{3d_i\lambda_A}
            \frac{d_B\lambda_j}{3d_j\lambda_B}.
$$
Each vacant arm integrates a pair of matrix entries with factor $1/3$. On each mark the contraction intertwines the two link translations and its scalar follows by taking the trace of the coupling projector. Thus the squared norm of the projected bare map is $d_A d_B/(9d_i d_j)$. Multiplication by $t^2\Lambda_w/\Lambda_f$ gives exactly $W_{ij,AB}$. In a merged output bin $F$, sum the $W$'s over reachable members. Cauchy first in the signed state and then inside each bin gives
$$
 C^\pm\le\sum_F \sqrt{q W^\pm_{ij,F}p^\pm_F}
 \le\sum_F\left(a_F q+\frac{W^\pm_{ij,F}}{4a_F}p^\pm_F\right)
 \qquad (a_F>0).
$$
Here $p^\pm_F$ has the two new arms of the indicated sign. The negative insertion dualizes the two source marks and dualizes both output marks back. The actual exterior is unchanged. Combining with (1) at $b=0$ and (2) gives the three price tests. The same mathematical inequalities apply at zero source mass.

## 4. Implementation and checks

The procedure in **rotate29.py** uses the 480 ordered placements in the older count, mask and histogram tables and the four original one-sided counts. It therefore covers 484 exterior choices and 4,896 ordered mark trials before duplicate removal. For each trial the search tests the two directed insertions and the mean. At vacant marks it also tests the stronger ray price. The search chooses the three support parameters and any Young prices numerically. It does not claim an optimum. The optional cap keeps the largest normalized row deficits.

The replay function accepts only integer-coded parameters and legal locations. It computes (1) exactly at those parameters. It first decreases $t$, $t'$, $\eta$ to safe lower endpoints in the nonnegative physical demands before using (1). For the ray, $b$ is half the lower endpoint for $\eta$. This order matters because (1) may have a negative right side. The replay uses upper enclosures for $W$ and rounds each final coefficient upwards on a $10^{-16}$ grid before integer normalization. All probability columns are nonnegative. The resulting linear inequalities hold independently of the values used for discovery.
