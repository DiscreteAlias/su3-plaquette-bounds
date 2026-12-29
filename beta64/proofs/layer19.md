# Repricing the common pair law

## A common pair law

Take outgoing holonomies $U=gA^\dagger$ and $V=gB^\dagger$ at a temporal link. Write $w=\sum_i\alpha_i\chi_i$ with $\alpha_0=1$, $\lambda_i=\alpha_i/d_i$. For exact labels put $q_i=\alpha_i\chi_i/w$ and sum those expressions in a pooled label. The $q_i$ may be complex. Nonnegativity of their integrated products comes from the transfer cut. Individual factors do not represent probabilities.

Let $P_{ij}=E_\mu q_i(U)q_j(V)$ in each geometry and $p_i=\sum_jP_{ij}$. The two tables have common one-face probabilities and both coarsen to the physical seven-label table $1,3,\bar3,6,\bar6,8,H$. The perpendicular entries use the second-label dual from the older square convention. The opposite entries come from two members of one axis pair in the six-face law. Both are exchange symmetric and invariant under simultaneous conjugation. All 256 ordered cells of each refinement are represented, with symmetries eliminated. The degree-four complement starts at degree five.

There is a single positive measure $d\nu=d\mu/(w(U)w(V))$ for each pair. For resolved indices it gives
$$
 \int\chi_i(U)\chi_j(V)d\nu=\frac{P_{ij}}{\alpha_i\alpha_j},\quad
 \int w(U)\chi_j(V)d\nu=\frac{p_j}{\alpha_j},\quad
 \int\chi_i(U)w(V)d\nu=\frac{p_i}{\alpha_i},\quad
 \int w(U)w(V)d\nu=1.
$$
In particular $\nu(1)=P_{00}$. The complement is obtained by subtraction from $w$, so these connections require no polynomial approximation of $1/w$. These are necessary conditions in an outer relaxation. A feasible numerical table need not possess a representing measure.

For energy reinsertion define $b_i=c\alpha_i$ and $g_i=(b_i'/b_i-t)/\delta$. Then $g_0=0$, $g_3=g_{\bar3}=1$ in representation notation, and
$$
Z_j=\sum_i g_iP_{ij},\quad \sum_jZ_j=y,\qquad
 \int h(U)w(U)\chi_j(V)d\nu=(t p_j+\delta Z_j)/\alpha_j .
$$
The tail in $Z_j$ is one variable per column, bounded below by its mass times a uniform lower charge. Its total is shared across the geometries. Exchange fixes the other orientation. These relations follow by differentiating the single unnormalized plaquette expansion, with all other couplings held fixed. The implementation brackets each finite $g_i$ by directed endpoints and uses the same column variables for all tests.

### Nine matrices and the Wilson joins

Let $f=(1,\chi_3,\chi_{\bar3},\chi_6,\chi_{\bar6},\chi_8)$. Write $f_a\bar f_c=\sum_i C_{iac}\chi_i$, computed by exact tensor multiplication. All products fit within degree four. The checked matrices are

| Test | Orders | Entries |
|---|---|---|
| Joint character Gram in $\nu$ | $36,36$ | $\sum_{ij}C_{iac}C_{jbd}P_{ij}/(\alpha_i\alpha_j)$ |
| Single-deletion scalar Gram | $6$ | $\sum_j C_{jab}p_j/\alpha_j$ |
| Weighted by $1/2+h(U)$ or $1-h(U)$ with $U$ restored | $6,6,6,6$ | Replace $p_j$ by $(1/2+t)p_j+\delta Z_j$ or $(1-t)p_j-\delta Z_j$ |
| Opposite label reflection | $16$ | $P_{i,\bar j}^{\rm opp}$ |
| Opposite gradient reflection | $5$ | $F_{i,\bar j}^{\rm opp}$ on the five nontrivial low labels |

Here $-1/2\le h\le1$, as follows by minimizing the sum of three eigenvalue cosines with the determinant constraint. The reflection tests use the fixed common link. For gradients take the row $\alpha_i(D_a\chi_i)(U)/w(U)$, with the derivative on the character alone. Reflection exchanges the staples and leaves the left-variation frame at $g$ fixed. Summing over $a$ preserves positivity. This convention fixes the sign of the last matrix.

For the lower bounds, a rational dual uses finitely many directions, which is sufficient to bound the infimum with **all** directions imposed. For the upper witnesses the checker tests the **whole matrices**, by positive leading principal determinants of integer matrices after subtracting an error allowance times the identity. If every entry changes by at most $\epsilon$, the norm error is at most the order times $\epsilon$. This check includes the finite character coefficient intervals. A failed eigensolver trial on its own is never offered as an upper bound.

### The shared-link equations, including the sign

Use the metric $-2\operatorname{Tr}(XY)$ on anti-Hermitian matrices. Write $\Gamma(f,g)=\sum_a D_a f D_a g$ without conjugation, $D_a$ a left variation of $g$, and $C_{(a,b)}=(a^2+ab+b^2+3a+3b)/3$. Define
$$
 F_{ij}=6\alpha_i\alpha_j\int\Gamma(\chi_i(U),\chi_j(V))\,d\nu.
$$
For each resolved $i,j$ on the generator layer, integration by parts gives
$$
 6C_i P_{ij}=F_{ij}+
 6\beta\alpha_i\alpha_j\sum_{\ell\ne p,q}
 \int \chi_j(V)\Gamma(\chi_i(U),h_\ell)\,d\nu.
$$
The derivative on the second character gives the join. The four remaining factors contribute their action derivatives. For a fundamental and a deleted second face this reduces, with $\tau=\operatorname{Tr}/3$, $z_p=\tau(U)$, to
$$
 16\int z_p\,d\nu
  =\beta\sum_{\ell\ne p,q}\int
  [\tau(UU_\ell^\dagger)-\tau(UU_\ell)+z_p(z_\ell-\bar z_\ell)]\,d\nu .
$$

The implementation eliminates the four-staple sum by exact substitution. The key identity is $\beta w_\ell D h_\ell=D w_\ell$. Expand the derivative in characters and use the **same six outgoing labels** before summing the remaining entries. For each fixed tuple, use the temporal cut with positive convolution $K$ and positive remainder $H_0$. The gauge link average projects to the invariant subspace at that vertex. On two representation slots the insertion is $-6\sum_a T_i^a\otimes T_j^a$ in Hermitian generator convention. The pair Casimir diagonalizes this operator with eigenvalues
$$
 k_{ijJ}=3(C_i+C_j-C_J),\qquad J\subset i\otimes j.
$$
Indeed the derivative inserts $iT^a$ on the same endpoint in both slots. The projector onto $J$ commutes with the joint gauge average, the label event and $K$. Hence the corresponding trace with $H_0$ is nonnegative by positivity of the commuting product. No commutation with $H_0$ is required. There is no assumption that projectors for overlapping pairs commute.

For tuple mass $p$ keep a conditional flux between $p\min k$ and $p\max k$. Only $J$ with a dual in the remaining product are admitted when all remaining labels are resolved. With one unresolved slot require an admissible higher channel after coupling $J$ to the other three. With two or more unresolved slots keep all possibilities. When the two endpoints differ the scalar interval is represented by $p\min k+(\max k-\min k)z$, $0\le z\le p$.

Gauge invariance gives $\sum_{\ell\ne p}F_{p\ell}^{\rm tuple}=6C_i p$ on each fully resolved tuple. With unresolved partners, eliminate their **sum** as the residual in that identity. This retains the projected scalar equations for two low marks, while relaxing constraints on individual higher partners. Averaging uses 12 unordered perpendicular or three opposite pairs per tuple and the exchange and conjugation multiplicities of the label pair. The stored aggregate flux uses a $36P$ shift. Its absolute unshifted value is at most $6\max C_i\,P$ by Cauchy–Schwarz on the two generators, so the code ceiling of 120 is safe.

For $3\otimes3$ and $3\otimes\bar3$ the fundamental completeness relation gives
$$
 6\Gamma_{11}=\chi_3(U)\chi_3(V)-3\operatorname{Tr}(UV),\qquad
 6\Gamma_{12}=3\operatorname{Tr}(UV^\dagger)-\chi_3(U)\bar\chi_3(V).
$$
Here subscripts 1 and 2 denote the fundamental and conjugate. Put $U_0=U-\tau(U)I$, and likewise for $V$. The normalized Hilbert–Schmidt Gram of $U_0,U_0^\dagger,V_0,V_0^\dagger$ integrated in $\nu$, scaled by nine, has commuting exchange and adjoint symmetries. With the indices 3 and 5 now meaning the sextet and adjoint, its four eigenvalues are
$$
 8P_{00}-P_{50}/\alpha_5
 +\epsilon(2P_{30}/\alpha_3-4P_{10}/\alpha_1)
 +\eta(F_{12}-\epsilon F_{11})/\alpha_1^2,\qquad \epsilon,\eta\in\{-1,1\}.
$$
Reality follows from conjugation invariance. The scalar trace part is already covered by the joint character Gram. The two signs on the flux terms differ.

## Repricing the comparison inequalities

The pinned public revision is [2f45fe8](https://github.com/DiscreteAlias/su3-plaquette-bounds/tree/2f45fe8d70fb59381ccf8914f62d7514fc7a0e1a). The reconstruction uses its geometry and coupling-independent rows.

**Character and charge bounds.** Put $x=\beta/6=16/15$. Walk from the singlet by tensoring with $3+\bar3$, keeping exact multiplicities through order 60. The omitted absolute character coefficient is at most
$$
 \beta^{61}/[61!(1-\beta/62)].
$$
This follows by summing the exponential majorant, using character orthogonality. With $b_i$ as above, $b_i'=\sum_{j\sim i} b_j/6$ over the six valid fundamental steps. Thus $t=b_3/(3b_0)$ using representation names, and $t'= (b_6+b_3+b_8+b_0)/(18 b_0)-t^2$. For degree $D$, the mean Taylor order is at least $D$, so $b_i'/b_i\ge D/\beta$. Check degrees below six directly for the original energy floor and below ten for the fine tail. The first complement has charge above 3 and the degree-five complement above 4. All charge variables and their column sums are bounded by 1 on the $y\le1$ branch. The other branch already beats the target.

**Vacant and occupied insertions.** For the directed fundamental comparison one needs the nonnegative character coefficients of $(\chi_3-\alpha_3)w$ in representation notation. The singlet is exact. Test degrees one to four directly. In higher degrees the monomial $\chi_3^k\bar\chi_3^\ell$ has $k+\ell\ge5$. Its multiplier after multiplying by $x$ is $k-x\alpha_3$. The two possibly negative levels $k=0,1$ are paired injectively with $(k+2,\ell-1)$, which contains the old tensor since $3\otimes3$ contains $\bar3$. Their weight ratios are $\ell x/[(k+1)(k+2)]$. The two required comparisons are checked at $\ell=5,4$. Conjugation gives the reverse test.

For the sextet plus its conjugate, tensor multiplication bounds the ratio below by $[D^2/2-(1+x)D]/x^2$ for $D\ge5$, using $k(k-1)+\ell(\ell-1)\ge(k+\ell)^2/2-(k+\ell)$. For the adjoint use $\chi_8=\chi_3\bar\chi_3-1$, the directed comparison on one factor and the average of both orders on the other. The lower bound is $3tD/(2x)-1$. The code checks degree five and all smaller nontrivial labels. This pays for the all-higher loops without importing a constant from six.

For the four fundamental input channels use the Fourier block formulas in Star, equations (1) through (3). The walk through order 100 checks every nontrivial degree below 50 with directed intervals and the correct Casimir sign. The two margins exceed 0.0031327 and 0.0780973. For $D\ge50$, the sum of the three active ratios is at least $2D(D-1)/[\beta(D+1)]$ by the neighbor dimension bound and the Taylor order. This increases with $D$. One twentieth of that sum controls the first comparison and $\min(t,k\lambda_6,k\lambda_8)$ times it controls the second. The check also covers the active ratio $17t/18$ after dividing the sum by six. Affinity reduces the second comparison to the four corners $k=1,3$ and $b=0,3/2$. A further independent Weyl-alternant calculation agreed on 2,652 finite coefficients at the two truncations.

Signed exterior tests keep the adjoint output on the opposite insertion sign. The real wing tests condition on the same remaining leg event on both sides, as in the adjacent-edge argument. The counts and marked-edge formulas use the new $\lambda_6,\lambda_8,t,t'/t$. The original interval generator is preserved for comparison. The separate point-specific algebra calls its own spectral check and disables the old endpoint-only bonus.

**Simultaneous inputs.** For each exact input $s=(i,j)$ on the parallel marks with vacant legs and unchanged spectators, let $p_s$ denote the input mass. For an allowed output $I\subset i\otimes3$ put $w_{iI}=d_I\lambda_i/(3d_i\lambda_I)$. Let $W_{sQ}$ sum $w_{iI}w_{jJ}$ over the reachable outcomes in bin $Q$. The two vacant legs contract each fundamental pair with Haar factor $1/3$. At a fixed fine output the contraction on either mark intertwines both translations, so distinct exact input labels are orthogonal. At distinct outputs the right projections separate them. The norm and pairing in the supplied proof pages therefore imply the existence of allocations
$$
 a_{sQ}\ge0,\quad \sum_s a_{sQ}\le P_Q,\qquad
 3t^2\sqrt{p_s}\le\sum_Q\sqrt{W_{sQ}a_{sQ}}.
$$
Take the squared norms of projections onto the corresponding orthogonal trial directions, apply Bessel in each bin and use Cauchy–Schwarz within that bin. Only the lower term in the cap comparison is used. Ordered outputs are kept disjoint even when symmetry makes their masses equal. The swapped trials retain only equal input labels in their separate allocation group. These are 38 comparisons with 438 source inequalities. For positive $r_Q$, Cauchy–Schwarz gives the linear supports $9t^4 p_s\le(\sum r_Q)\sum W_{sQ}a_{sQ}/r_Q$. The broader upper-witness test directly bounds all the square roots from below with exact integer square roots and lower endpoints for the true weights.

**Extra measured rows.** In the weighted-mark estimate use the exact masses $a_{FF}$ and $o_{FF}$ with both occupied labels fundamental instead of charging the unmeasured difference. On the fundamental mark the relevant two means are exactly $2a_{FF},2o_{FF}$ by incidence. The higher-output propagation test uses $(6m+8n)^2/[1/(2m^4)+1/n^4]$ rounded down, $m=\lambda_6,n=\lambda_8$, with the parenthesis $U-h_{\mathrm{count}}/128$ from the all-higher trial. If that parenthesis is negative the weakened comparison follows from nonnegativity.

Write $p$ for the vacant square probability and $z$ for the rotated active cap mass used in Conditional. For the fundamental circulation event the trial with amplitude $\gamma$ gives
$$
 2 P_{1111}\ \ge\ 18t^6\big[(2\gamma-\gamma^2)p+
 2\gamma(t'/t^2)z\big].
$$
The four indices here are cyclic spatial labels, summed over the exterior. The quadratic comes from subtracting the squared trial norm. The required expression is $1-(1-\gamma)^2$.
