# Resolving the upper charges

## Definitions and scope

The measure is the isotropic four-dimensional SU(3) Wilson measure on an even periodic hypercube of side $L\ge4$. For normalized Haar measure and a plaquette holonomy $U_p$ put
$$
 h(U)=\operatorname{Re}\operatorname{Tr}(U)/3,\quad
 c=\int e^{\beta h}\,dU,\quad v=e^{\beta h}/c,\quad t=(\log c)',\quad
 \delta=t'/t,\quad u_L=E_\mu h(U_p),\quad y=(u_L-t)/\delta .
$$
At $\beta=32/5$, $t\simeq0.447838218840818$ and $\delta\simeq0.137612404347648$. The target is
$$
 y\ge72t^6 \quad\Longleftrightarrow\quad
 u_L\ge t+72t^5t'\simeq0.52776954201452.
$$

The central square is cyclically oriented as $(e,a,c,b)$, with table order $(e,c,a,b)$. The two marks are $e,c$ and the legs are $a,b$. Each mark has three parallel exterior links. Their local orientations are opposite on the two sides. The four square classes are the vacuum $0$, the two fundamental signs $+,-$, and the high class $H$. The seven classes resolve $H$ into $6,\bar6,8$ and the remaining tail. The table $Y$ uses seven labels and two exterior vacancy counts $k,l$. The four-label tables $J,R$ use signed exterior histograms in order $(0,+,-,H)$ and occupancy masks in bent-straight-bent order, respectively. Their projections agree with the same four-label count table $X$ and the two wing interfaces.

At fixed counts write $r$ for an ordered exterior pair in either $J$ or $R$. A cell with two vacancies on one opposite pair and input $s=(i,j)$ on the other has mass $p_{rs}$. In the mark comparison $i,j$ vary separately. In the scalar leg comparison they agree. For exact outputs $A\subset3\otimes i$, $B\subset3\otimes j$, put
$$
 \theta=3t^2,\qquad
 w_{iA}=\frac{d_A\lambda_i}{3d_i\lambda_A},\quad
 W_{sf}=w_{iA}w_{jB},\qquad f=(A,B),
$$
where $\lambda_i$ is the positive Fourier eigenvalue of $v$. Sum weights when a fine output class includes multiple reachable exact labels. The outputs on the previously vacant pair are both positive fundamentals. Let $Y_f$ denote the resolved count mass, $\pi f$ its four-class projection, and $m_{rQ}$ the local mass in ordered bin $Q$. Symmetry may identify their numeric columns. Ordered capacities and terms are still counted separately.

## Repairing the unresolved representation charges

The two pair tables in the earlier hybrid use all 15 exact labels of degree at most four and one tail $T$ for degree at least five. This tail differs from the high classes of the signed square tables. Write $v=\sum_i\alpha_i\chi_i$, $A_i=d_i\alpha_i$, and
$g_i=((\log(c\alpha_i))'-t)/\delta$.
The unresolved contribution to the energy in column $j$ of the pair table $P$ is $Q_j=\sum_{i\in T}g_iP_{ij}$. Absolute character bounds after deleting both weights give
$$
 P_{ij}\le A_i A_jP_{00},\qquad
 Q_j\le hP_{Tj}+A_jP_{00}\sum_{i\in T} A_i(g_i-h)_+ \quad(h\ge0).
$$
For a pooled second label use the sum of its $A_i$. The independent majorant in `review23point/TAIL.md` at $h=25$ proves $Q_j\le25P_{Tj}+2\cdot10^{-10}P_{00}$. In order of the four assignments below the original records fail this simple cap in 10, 18, 14 and 18 of 32 ordered cells. Keeping those raw charges would invalidate any claim of feasibility with the additional cap.

**Constructive repair.** Let $q=Q/p_T$ use the common total tail charge and one-face tail mass. Replace $Q_j$ in each geometry by $qP_{Tj}$ and move the corresponding conditional energy coordinate by exactly the same amount. The two sums remain $Q$ and the objective stays fixed. The changed columns are auxiliary first moments only. All measured masses, plans and signed tables stay fixed. The supplied gzip vectors are the original proposals. `restore23.py` constructs the corrected witnesses deterministically and the verifier checks them again.

The four values of $q$ are approximately $7.05176,10.13224,11.40364,11.66928$. Each lies strictly between the charges of $a=(2,3)$ and $b=(5,6)$, about 5.17299 and 11.81851. Within the tail put probability $(g_b-q)/(g_b-g_a)$ on the first conjugate pair, split equally, and the remainder on the second pair, also split equally. Use the same distribution for every tail occurrence in either pair law, independently within a double-tail cell. This gives the asserted first moments exactly.
