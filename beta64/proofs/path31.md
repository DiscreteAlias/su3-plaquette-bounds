# Shared private-path exchange

These tests use the isotropic periodic Wilson lattice at $\beta=32/5$, even $L\ge4$, the previous positive slab state $R=K^{1/2}HK^{1/2}/Z$, and its axial reflection comparison for real fundamental, sextet and adjoint characters. All quantities below are subnormalized. The measurements and comparisons refer to one physical state. The tests give necessary conditions on its marginals.

## The priced Gram matrix

Use the four ordered wings at a central link $e$ in direction $x$. Fix the opposite occupancy mask $d$. For the two arm masks $a,b$, write $T=(d,a,b)$ and $T-i=(d\setminus i,a\setminus i,b\setminus i)$ when bit $i$ is present in all three. Set $p_i(T)=W_0(T-i)$. The target projector $\Pi_T$ has central class $m=1$ for the two fundamentals or $m=2$ for the remaining nontrivial representations.

Use $r=3$ for class 1 and $r=6,8$ for class 2. Write $\Sigma_r$ for the distinct conjugate choices, $D_r=|\Sigma_r|d_r^2=18,72,64$, and $f_r=|\Sigma_r|^{-1/2}\sum_{\sigma\in\Sigma_r}\chi_\sigma$. Use positive constants with $h_r^2\le D_r\lambda_r^6$, rounded down as in adjacent30.py. Define $H_m=\sum_r h_r^2$. On square $i$ let $B_{ir}=|f_r\rangle\langle o|$ with the ordered spectator projectors from $T$ on all other wings. Its image lies in $\Pi_T$ and its squared norm in the state is $p_i$. Images of distinct $r$'s are orthogonal by the central link.

Choose an individual real nonnegative arm vector $x_i$ for each path. It vanishes unless $a$ contains $i$ and $d$ contains $i$. Put $F_i(a,b)=x_i(a)x_i(b)$. The inherited axial comparison gives
$$
 \sum_{a,b} F_i\operatorname{Re}\operatorname{Tr} R B_{ir}
 \ge h_r\sum_{a,b}F_i p_i .
$$
Indeed the arm weight is positive semidefinite on the remaining three bits. The spatial crossing multiplier is $\lambda_r^2 f_r-h_r$ times the normalized Wilson weight, positive in Fourier order by the earlier real character bound. No sign of an individual unmatched entry is needed.

Take $w_{ab}>0$ at every nonempty term and $w_{ab}=0$ elsewhere. Expand the squared state norm of
$\sqrt{w_{ab}}\Pi_T-w_{ab}^{-1/2}\sum_{i,r}h_r F_i B_{ir}$, sum over $a,b$, and use the comparison. With $C_{ij,r}=\operatorname{Re}\operatorname{Tr} R B_{ir}^\dagger B_{jr}$ one obtains
$$
 0\le\sum_{a,b}\left[
 w_{ab} W_m(T)+H_m\sum_i(F_i^2/w_{ab}-2F_i)p_i
 +2\sum_{i<j,r} h_r^2\theta_{ab} C_{ij,r}\right],
 \qquad \theta_{ab}=F_i F_j/w_{ab}. \tag{1}
$$
Terms at zero weight are omitted. The exchange price depends on the pair $i,j$.

## A single exchange seen from both squares

Let $P_i$ be the private three-link holonomy in the orientation from the tail of $e$ to its head. A common orthonormal link basis on $e$ gives a Schmidt expansion
$f_{ir}=D_r^{-1/2}\sum_\ell |\ell\rangle_e |v_{i\ell}\rangle$, with $v_{i\ell}$ the normalized conjugate matrix entries of $P_i$. Hence $D_r B_{ir}^\dagger B_{jr}$ is the partial isometry
$$
 \sum_\ell |o_i,v_{j\ell}\rangle\langle v_{i\ell},o_j|
$$
with central vacuum and the common spectator projectors. Its initial space lies in the event $E_i$ with central vacuum, all three private letters of $i$ in one cyclic sign of $r$, and path $j$ vacant. Its final space lies in $E_j$ with the roles exchanged. Sum over the allowed signs in the two events. The remaining wings keep their ordered labels.

The two remote masks $u,v$ are the three parallel neighbors of $c_i,c_j$ respectively, each excluding $e$. These are precisely the reflected exterior masks of the two squares, based at their translated opposite edges. They are disjoint from the seven active links. A common remote link receives one projector. An inconsistent pair of masks gives zero. This includes the common outer corner of a bent pair and the coincident opposite coordinate of a straight pair at $L=4$.

Insert these commuting projectors in the trace defining $D_r C_{ij,r}$ to get $z_{abuv}$. Let $q^i_{abuv}, q^j_{abuv}$ be the corresponding event masses. Orthogonal resolution of the identity and Cauchy give
$$
 \sum_{u,v} z_{abuv}=D_r C_{ij,r}(T),\qquad
 |z_{abuv}|\le \sqrt{q^i_{abuv}q^j_{abuv}},\qquad
 \sum_{u,v}q^i_{abuv}\le p_j(T).
 \tag{2}
$$
The $u$- and $v$-sums are the two marginal exchange entries of this same conditional matrix element. This identity also follows by first tracing every link outside the seven-link patch and its spectators. Reflection or translation of the entire construction transports the same entries, with interchange of $i,j$ giving complex conjugation before taking real parts.

For the first program put $k=5-|d|$, where $|d|$ counts occupied bits. Summing $q^i$ over all arm pairs and both exteriors costs at most $M_r=\sum_{\sigma\in\Sigma_r}\mathrm{sq}(0,\sigma,\sigma,\sigma,k)$. Exactly $k$ of the other three parallel links are vacant, since both $i,j$ are removed from the occupied count. The same bound holds for $q^j$. For each pair choose $0\le b_0\le\max\theta$. The first program replaces $2D_r\sum_{ab}\theta_{ab} C_{ij,r}$ by its upper bound
$$
 2 b_0 M_r+\sum_{ab}(\theta_{ab}-b_0)_+(p_i+p_j).
 \tag{3}
$$
Choosing zero uses only the unrefined norm cap.

## The sign constraint from axial reflection

The matrix $[C_{ij,r}(d,a,b)]_{ab}$ restricted to masks containing $i,j$ is positive semidefinite. To see this, restore temporal transport in the slab trace. For the active links the two factors of $K^{1/2}$ contribute $\lambda_r^3$. The central and unused private inputs or outputs are vacuum. The kernel of the exchange before the outer projectors is a positive constant times the real sum of characters of $P_i^\text{in}(P_j^\text{out})^{-1}$. Write $P_i=V_i c_i U_i^{-1}$ for left and right transverse links $V_i,U_i$. Denote the temporal transports at the two central endpoints by $q_L,q_R$, and mark the transported slice by primes. Then $P_i^\text{in}=q_L V_i' c_i'(U_i')^{-1}q_R^{-1}$. All inner transports cancel in the path product. Axial bond gauge fixing sets the $x$ crossings to identity at both ends. Cyclicity makes the character argument
$$
 (U_j^{-1}q_R U_i')^{-1}(V_j^{-1}q_L V_i').
$$
This is a positive character kernel in the two reflected half paths. Exchanging the ends conjugates the character and preserves the real sum. The remaining fixed parallel labels have positive character kernels. The two arm masks provide the reflected half functions as in the earlier slab proof. Ordinary crossing kernels and the second periodic mirror are unchanged. Thus the real quadratic form is nonnegative even for signed vectors. The same argument works at fixed consistent remote masks of parallel crossings.

Consequently one can increase the contraction in (1) by adding a positive semidefinite matrix to $\theta$. The second program uses a nonnegative sum of $(e_a-e_b)(e_a-e_b)^\top$ on the selected indices. Write $L$ for that matrix and $\xi_{ab}=|\theta_{ab}+L_{ab}|$. This step uses the sign of a quadratic form in the actual exchange entries.

## One payment for the two translated views

For a fundamental exchange define $g_i$ as the three bits of $d\setminus\{i,j\}$ after $i$ in cyclic order. Define $g_i^+$ with $j$ included. Use measured upper bounds
$$
 M_i(u)=\sum_{\sigma\in\Sigma_r} R_{\rm tab}(0,\sigma,\sigma,\sigma;g_i,u),\qquad
 V_i(u)=R_{\rm tab}(0,0,0,0;g_i^+,u).
$$
Summing $q^i$ over $a,b,v$ costs at most $M_i(u)$. Summing $q^j$ over the same indices costs at most $V_i(u)$, since path $i$ is then vacant. The other view exchanges $i,u$ with $j,v$. These are upper bounds because unobserved arms and some exact letters are dropped. For the higher representations use vacancy counts for the remote labels, with the seven table and near counts $k$ for $M$ and $k-1$ for $V$. The larger near events permit all orientations at these counts.

Choose nonnegative $\alpha_i(u),\beta_i(u),\alpha_j(v),\beta_j(v)$ satisfying
$$
 [\alpha_i(u)+\beta_j(v)][\beta_i(u)+\alpha_j(v)]\ge1
 \quad\hbox{for every }u,v .
$$
Including impossible pairs only restricts the prices. Applying Young's inequality to the same $z_{abuv}$ as seen in both marginalizations gives a bound on $2\sum_{abuv}|z_{abuv}|$ of
$$
 V=\sum_u(\alpha_i M_i+\beta_i V_i)+\sum_v(\alpha_j M_j+\beta_j V_j).
$$
The single product condition couples both translated views. With $\tau\ge0$ and $l_{ab}>0$, (2) now gives the upper replacement for $2D_r\sum_{ab}\theta_{ab}C_{ij,r}$
$$
 \tau V+\sum_{ab}(\xi_{ab}-\tau)_+
 \left(l_{ab}p_j+l_{ab}^{-1}p_i\right).
 \tag{4}
$$
This establishes the second set of measured rows. It is a partial consistency test. It does not construct a positive global state or require all unobserved marginals to have a simultaneous completion.

## Replay

In path31.py and pathrp31.py codes 1, 3, 5 indicate representations $3,6,8$. Both append functions reconstruct all weights as fractions, check the price restrictions and round the final left-hand coefficients upwards on nonnegative columns before clearing denominators. Search routines use floating numbers to choose the vectors and prices. The far prices are checked by an integer product for every pair of masks. No numerical optimizer status enters the proof. The second generator can take the first plan as its third argument.

## A bent pair where the translated constraints change the answer

Take $d=3$, bits $i=1,j=2$, the fundamental character and arm masks in order $1,2,7,11$. Set
$$
 x_i=(13,0,9,9),\qquad x_j=(0,13,9,9),\qquad
 w=\begin{pmatrix}
 169&0&124&126\\
 0&169&126&124\\
 124&126&63&34\\
 126&124&34&63
 \end{pmatrix}.
$$
All omitted entries are zero. In (4) take $L=0,\tau=9^4/63$, and $l_{ab}=1$. On both sides take $(\alpha,\beta)=(1,0),(2/3,1/2),(1/4,3)$ when the remote mask has at most one, exactly two or exactly three occupied links, respectively. Every product in the price condition is at least one.

On H let $X=2D_3\sum_{ab}\theta_{ab}C_{ij,3}$. Equation (1) requires $X>0.34061791$. The two translated views give $X<0.32459081$. The separate pairwise norm caps instead allow up to $0.35192421\ldots$ in this test. Even optimizing the $w_{ab}$ over all positive choices while retaining these two arm vectors leaves positive slack above $0.00008630$ for the norm-only comparison. To check this last claim set
$$
 K_{ab}=F_i^2p_i+F_j^2p_j+2F_iF_j\sqrt{p_ip_j}/D_3 .
$$
With the norm upper bound in (1), minimizing over the positive weights gives the sum of
$2\sqrt{W_1 H_1 K_{ab}}-2H_1(F_i p_i+F_j p_j)$.
