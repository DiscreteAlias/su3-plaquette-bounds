# Resolved space–time comparison at both ends of the slab

This argument assumes the Wilson action at $\beta=32/5$, Haar probability and an isotropic periodic four-dimensional cube of even side $L\ge4$. It uses the transfer normalization and bond reflection hypotheses of the previous slab and reflection audits.

## Four reflected faces

Fix arbitrary exact parallel inputs $i,j$ and an exterior made up only of parallel $x$–time labels in the same unit interval in $x$ and time. These include each ordered count, histogram or mask event used here. On the elementary cube take the two temporal arms $a,b$ and two spatial faces $s,l$ in outward orientations. Their first two steps are $(+y,+t)$ at $x=1$, $(-y,+t)$ at $x=0$, $(+y,+x)$ at time zero and $(+x,+y)$ at time one. The letters $t$ in these steps indicate time.

Use $A_{ab;sl}$ for the real normalized character integral with those four labels, leaving the other factors and partition function as in the previous reflection audit. At fixed $s,l$, the matrix on $a,b$ is positive semidefinite. Fix the $x$ bond crossings to identity by disjoint endpoint gauges on both mirrors. All prescribed parallel and spatial faces then give positive character kernels between the two halves. The two temporal arm factors are reflected conjugates. This argument permits either order of exterior labels. The two planes remain disjoint at side four.

Bond reflection in $x$ or time followed by conjugation exchanges the members of the corresponding pair. Interchanging $x$ with time and conjugating sends $(a,b,s,l)$ to $(l,s,b,a)$ and preserves every parallel label. Therefore $A_{ab;sl}=A_{sl;ab}$ with each pair symmetric. The identities survive coarsening all four indices by the same map, by congruence on the arms and addition over spatial labels. In particular $A_{00;sl}\ge0$ and $P_{ab}=\sum_{s,l}A_{ab;sl}$ is measured. These statements concern fixed parallel inputs with no additional transverse conditioning.

## Eliminating the unmeasured tensor

For any symmetric coefficients $f_{sl}$ choose a real symmetric matrix $Z$ and a tensor $K_{sl;ab}$ symmetric inside each pair and skew under exchange of the pairs. Impose, for every unordered pair $s,l$,

$$
 B^{sl}_{ab}=f_{sl}\mathbf1_{a=b=0}-Z_{ab}+K_{sl;ab},\qquad B^{sl}\succeq0.
$$

Contracting with $A_{ab;sl}$ and summing all **ordered** indices gives

$$
 \sum_{s,l} f_{sl} A_{00;sl}\ge \sum_{a,b} Z_{ab}P_{ab}. \tag{2}
$$

The skew term vanishes, including all multiplicities. This uses six matrices of order three for (1), and ten matrices of order four for the general prices in `leap30.py`.

For (1), order pairs as $00,0F,0H,FF,FH,HH$. Take $100f=(0,50,95,115,174,245)$ and $100Z=(-13,62,160,-82,-212,-566)$. Read the strict upper triangle of $100K$ by rows as
$$
 (25,68,36,74,134,\ 4,23,49,87,\ 34,65,100,\ -33,-122,\ -86).
$$
The leading principal determinants of the six integer matrices $100B^{sl}$ are $(13,165,488)$, $(38,146,244)$, $(40,284,624)$, $(92,319,11132)$, $(113,674,12373)$ and $(124,3095,38714)$. For $v=(0,1,1.9)$ one has $f_{sl}\le (v_s+v_l+\eta v_sv_l)/2$.

## Two ends at arbitrary exact parallel inputs

Write $w=(i,0,j,0)$ in cyclic order. At a fixed exterior let $R$ denote the subnormalized positive slab state of the square. Use the unnormalized fundamental trace $M^+$ around the square starting with $+x,+y$ and its conjugate $M^-$. For either sign or their arithmetic mean take $M=\sum_\sigma h_\sigma M^\sigma$ and define

$$
 V_w=t\sum_f\sqrt{\Lambda_w/\Lambda_f}\,\Pi_f M\Pi_w,
 \qquad \Lambda_w=\prod_{k\in w}\lambda_k .
$$

Expanding the two end insertions as in the previous reflection audit yields
$$
 D_w=\operatorname{Tr}(R V_w V_w^*)=\sum_{s,l} d_s d_l A_{00;sl}
$$
on the full alphabet. The factor of $t$ in $V_w$ is present at **each** end. In the transfer trace the central input contributes $\Lambda_w$ while the outside half convolutions contribute $\sqrt{\Lambda_f\Lambda_{f'}}$. The inserted trace at the second end is conjugated and its spatial face has the opposite orientation relative to the first. Thus the two scalar ratios use the same convention. If $\alpha_S=d(S)\lambda_S$ and $v_{\rm W}$ is the normalized Wilson weight, then
$$
 d_s=t\sum_\sigma h_\sigma [\chi_{\bar s}](\chi_\sigma v_{\rm W})/\alpha_{\bar s}.
$$
For the mean $d_s=3t^2+3t'g_s$ with the inherited energy charge $g_s$. In bins $0,+,-,H$, write $d_s\ge\theta+g v_s$ using $\theta=3t^2$. For the mean use $g=3t'$, $v=(0,1,1,1.9)$. For positive insertion take $gv=(0,.15344,.21632,.31050)$ from the earlier directed gap calculation, with $g=.15344$. Negative insertion exchanges the two fundamentals. The energy bound and the all-label directed gap are inherited spectral hypotheses.

All these ratios and the entries $A_{00;sl}$ are nonnegative. For replay we may decrease $\theta,g$ to positive rational lower endpoints before expanding the product. Use any
$$
 f_{sl}\le (v_s+v_l)/2+g v_s v_l/(2\theta).
$$
Combining with (2) gives the linear demand
$$
 D_w\ge \theta^2 P_{00} + 2\theta g\sum_{a,b}Z_{ab}P_{ab}. \tag{3}
$$
Using the endpoints before expansion avoids assuming that the last sum is nonnegative.

## Common output prices

For every exact output of a single sign, the squared norm on the source is scalar,
$$
 W_{wf}=\frac{d(A)\lambda_i}{3d(i)\lambda_A}
          \frac{d(B)\lambda_j}{3d(j)\lambda_B},
$$
with new arm letters both of the indicated sign and parallel outputs $A,B$. This includes the $t^2$ from the operator definition. The two vacuum arms give factors $1/3$ by Haar orthogonality. On each mark the remaining contraction sums $M_{mn}^*\Pi_A M_{mn}$ over fundamental matrix entries. It commutes with both link translations, so it is scalar on the $i$-block and vanishes between distinct irreducible blocks. Its scalar is $d(A)/d(i)$ for an allowed branch, obtained by tracing the multiplicity-one coupling projector. Thus the output ranges projected to the **same exact output** from distinct ordered mark sources are orthogonal. Distinct signs have different exact arm labels. These arguments are unchanged with the identity on any untouched exterior.

Price each ordered output bin $F$ by $c_F>0$ and set $S_w=\sum_F W_{wF}/c_F$, where $W_{wF}$ sums the preceding weights times $h_\sigma^2$ over reachable exact outputs in $F$. For $C=\sum_F c_F\Pi_F$ the operators $C^{-1/2}V_w$ on the priced subspace have orthogonal ranges and squared norms $S_w$. Hence $\sum_w V_w V_w^*/S_w\preceq C$. The same price remains valid on replacing $S_w$ by any upper enclosure. Taking the trace and applying (3) proves

$$
 \boxed{\sum_F c_F p_F\ge\sum_w
 \frac{\theta^2P_{00}^{w}+2\theta g\sum_{a,b} Z^w_{ab}P^w_{ab}}{S_w}.}
$$

Each ordered source is used at most once in a row. One may select different insertions for different sources. For the vacuum source with equal prices one and mean insertion, $S_w=1/(2t^2)$. This gives (1). Coarse outputs are charged in full and are distinguished before orbit identification.

## Matched occupied arms

The separate file `charged30.py` uses the same space–time exchange at an occupied matched pair. In cyclic coordinates take $w=(i,h,j,h)$ with $i,j\in\{0,+,-\}$ and $h\in\{+,-\}$. Use three bins $0,h,\text{rest}$ on each of the four reflected labels. The coefficient on the last bin is the smaller directed gap among the remaining nontrivial labels, or the unit charge for a mean insertion. All reflection assertions used for (2) persist. In particular the diagonal entries $A_{hh;sl}$ are nonnegative. The six matrices now use $\mathbf1_{a=b=h}$ in place of $\mathbf1_{a=b=0}$. The resulting demand is (3) with $P_{hh}$ replacing $P_{00}$. If the optional support is empty, keep just $\theta^2P_{hh}$.

For this extension use a separate output budget per source. The two insertion signs have disjoint exact output words by triality. For each sign the earlier four-edge corner calculation decomposes the input by the four vertex charges $\xi$. On the sector $\xi$, the squared singular values of $\Pi_f M^\sigma\Pi_w$ are the scalar $N^\sigma_{\xi f}$ computed by `corners27.tensor`. Conjugating every label preserves the sector order since the two choices at a nontrivial corner have distinct dimensions. The exact operator norm bound for the weighted insertion before cost rounding is therefore

$$
 S_w=\max_\xi\sum_{\sigma,f}
 \frac{h_\sigma^2 t^2\Lambda_w N^\sigma_{\xi f}}{c_{[f]}\Lambda_f}.
$$

Here $[f]$ is the ordered measured bin. If opposite signs give outputs that coarsen to the same bin, their contributions are added inside the maximum and the bin is paid once. The operator $C^{-1/2}V_w$ has squared norm bounded by this number. Thus $D_w\le S_w\sum_F c_Fp_F$. There is no need for orthogonality between different sources, since each row uses just one. The code uses upper enclosures in $S_w$ and rounds the final nonnegative-column coefficients upwards. The proof still relies on the inherited corner decomposition.
