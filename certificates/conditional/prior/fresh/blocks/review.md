# Four-wing reflection audit

**Verdict.** The positional lift, the 34 matrices and their signs and multiplicities pass this audit, including at side four. The bridge agrees coefficient by coefficient with the recovered signed archive when the vacant-mark binary index is `lambda w: keys['wing',0,w]`. A single necessary inequality already excludes the archived integer point. Excluding that point does not establish a better floor.

The most useful further tests are a conditional cube bound on existing `J` entries and a two-coordinate test on each positional matrix. The latter catches an explicit positive table that passes every one of the 344 positional and 91 compact sign tests. A separate test uses the retained distinction between a fundamental and a higher sole leg. It detects a failure even when all 34 binary matrices are positive semidefinite.

## What was checked

The original files were left untouched. The independent reconstruction starts from raw sector labels, generates spatial orbits by two coordinate reflections, a physical reflection of the marked link and global conjugation, and builds all 256 ordered matrices before quotienting. It checks the existing compressed exports and a fresh regeneration. The archived comparison uses the real 39,934-column model with 11,442 equations and 43,620 inequalities. It verifies the integer point against these rows before testing the new inclusions.

| Quantity | Independent result |
| --- | ---: |
| Ordered positional words | 104,976 |
| Positional orbit columns | 4,422 |
| Ordered matrix cells | 65,536 |
| Distinct blocks of order 16 | 34 |
| Representative upper-triangle entries | 4,624 |
| Compact multiset columns after conjugation | 1,060 |
| Binary vacant-mark wing orbits | 378 |
| Ordered signed `J` atoms | 102,400 |
| Archive `J` columns | 16,424 |
| Compact equations and sign rows | 625 and 91 |
| Positional equations with binary projection and sign rows | 1,003 and 344 |

### Why complex signs are allowed

Let the spatial mark point along \(+x\) at the origin. Order the four transverse offsets \(+y,+z,-y,-z\). Every cyclic opposite runs along \(-x\). The arm legs on \(x=0,1\) are the two halves, and \(t\) denotes the original transfer direction. Temporal sector projections correspond to replacing whole temporal plaquette weights by their character summands. The positivity of the cut probability law makes each pattern mass nonnegative. The matrix argument also needs spatial reflection positivity.

Reflect \(x\mapsto1-x\bmod L\). The crossing bonds are based at \(x=0,L/2\) and their endpoint layers are \(0,1,L/2,L/2+1\), four distinct layers for even \(L\ge4\). Gauge-fix each crossing bond at one endpoint. These changes of variables are disjoint and preserve Haar measure. Gauge invariance permits the change on both seams. A crossing of fixed representation \(R\) now has a kernel proportional to

\[
 \chi_R(gh^{-1})=\sum_{ij}R(g)_{ij}\overline{R(h)_{ij}} .
\]

The proportionality factor \(d_R\lambda_R\) is nonnegative. Reversing the orientation replaces the features by their conjugates and still gives a positive Hermitian kernel. Independent fixed choices of fundamental or dual on different crossings are thus valid. One must retain the oriented product with the inverse on the opposite side. A non-real character need not be positive pointwise. Products and sums with nonnegative coefficients preserve kernel positivity, covering the opposite seam, the higher aggregate, and untouched faces.

For coefficients \(v_\alpha\), the left half-function is the linear combination of products of the four prescribed interior factors \(V,A\), with all unchanged interior weights. The right half-function is its reflected conjugate. These binary interior factors are real, including \(A=v-1\). Integration against the crossing kernel gives \(v^*G_{\mathbf c}v\ge0\) without summing over \(\mathbf c\) and its dual. Reflection in \(x\) exchanges the legs and dualizes the cyclic opposites. Global conjugation restores every label, so \(G_{\mathbf c}\) is real symmetric. Transverse motions only permute positions. Flipping a single fundamental sign independently is not a symmetry.

At \(L=4\), the four transverse neighbors remain distinct. For two adjacent parallel marks the exterior coordinates \((0,1),(-1,0),(0,-1)\) and \((1,1),(2,0),(1,-1)\) are also distinct mod four. The code checks the two seams, the 13 links on the star and the ten links underlying `J` on tori of sides 4, 6 and 8. It also checks integer-complex matrix-element identities on monomial elements of SU(3). The general assertion follows from the displayed kernel identity.

### Counts, normalization and the bridge

The vacant opposite has six letters, and each of the other three labels has four. For a letter involution with \(t_0\) fixed letters out of \(n\), the sum of fixed-word counts over the eight transverse motions is

\[
 F(n,t_0)=t_0^4+2nt_0^2+3n^2+2n.
\]

The cycle types are \(1^4,1^22,2^2,4\) with multiplicities \(1,2,3,2\). Hence the word count is \(\sum_{t_0=18,8,10,4} F(18,t_0)/32=4422\), the fixed-label count is \((F(4,4)+F(4,2))/16=34\), and the binary count is \((F(8,8)+F(8,4))/16=378\). For the compact lift seven tokens are self-dual and three pairs are exchanged. There are \(210+3\cdot28+6=300\) fixed multisets of four. Averaging with all 1,820 gives 1,060.

A positional column of mass \(m\) on an orbit \(B\) contributes \(m/|B|\) per distinct image. The coefficient in one cell is
\[
 \frac{\#\{w\in B:(\mathbf c(w),\alpha(w),\gamma(w))=(\mathbf c,\alpha,\gamma)\}}{|B|}.
\]
The numerator can exceed one because the sole-leg split is summed out. There is no extra factor for conjugation, for endpoint exchange or for the orbit of \(\mathbf c\). The latter factor enters only when recovering the total mass from representative matrices. Every column recovers mass one in that check. Use integer mask \(\sum_i2^i\alpha_i\) for the row index. The lexicographic tuple listing in the original matrix code is used only to allocate the 16 rows.

The archived `J` index represents one ordered event, including multiplicities already summed inside each exterior histogram. The two triples are oriented along \(-x,+x\) respectively. The two coordinate mirrors combined with global conjugation generate leg exchange and exchange of the two marks together with their histograms. The archived `W` columns instead carry total orbit masses. We compared every ordered `J` index and every distinct `W` image against the archive. For the one-wing table, each multiset or positional orbit contributes its average multiplicity across four possible positions. Thus the right side in `4near` must sum **four** times the ordered `J` events, counting repeated compressed indices. The equations consist of 330 count rows, 35 signed histograms, \(13\cdot20=260\) one-wing cells and optionally 378 binary rows.

The multiset criterion is sufficient for its named marginals by randomly ordering each multiset. The reduced implementation also requires charge-invariant data, as is appropriate here. This argument alone supplies no joint coupling with every exterior variable.

The first direct inclusion gives the archived integer slack
\[
 \frac{-404997683253244944000}{72000000000000100078500}
 =-0.00562496782296\ldots .
\]
The other inclusion gives \(+0.06994879431054\ldots\). The first uses that a unique higher opposite whose two legs are vacant forces exactly one type-7 wing. An independent enumeration also reproduces the page-five example with all 30 histogram interval checks passing and \(1/2\le0\) required by the inclusion.


## Stronger local tests

### A violation missed by every fixed sign row

The original parity example gives exactly \(-1/32\) on the all-plus matrix. Its stated marginal claims pass. The joint `4side` projection also retains the residual signed histogram together with the all-exterior-legs-vacant flag, and differs from the product reference in 64 cells. The original `bridge.extension` does not use this projection.

There is a stronger example. On four fundamental signs \(s_i=\pm1\) and binary endpoint patterns \(a,b\), use

\[
 P(\mathbf s,a,b)=2^{-12}\left(1+\tfrac12\prod_i s_i\prod_i(a_i-b_i)\right).
\]

This law is strictly positive on its indicated support and invariant under the required symmetries. Its entire compact law agrees with the uniform product. For any fixed signs and compact types, each contributing difference term cancels on reversing a singleton leg. The binary projection agrees upon summing a sign. A distinguished wing with the other-leg vacancy flag also agrees. The perturbation vanishes when all other legs are vacant, and its unrestricted sum over those legs vanishes. This proves agreement even for `4side`.

For any Walsh vector \(w(a)=(-1)^{m\cdot a}\), its quadratic perturbation factors into four sums of the form \(\sum_{x,y}(-1)^{m_i(x+y)}(x-y)=0\). Thus all 344 positional rows and all 91 compact rows have product values. At all-plus, the submatrix indexed by \(0000,1111\) is \(8192^{-1}\left(\begin{smallmatrix}2&3\\3&2\end{smallmatrix}\right)\). The difference vector gives \(-1/4096\). The 34 extra rows from `pair_cuts` use this direction. This is a separation of local tables, not proof that any of the projected data lack a positive extension.

### Using the retained fundamental or higher split

Fix \(c_i=0\). On endpoint \(i\) give an occupied fundamental or dual leg value \(+1\), and an occupied higher leg value \(-1\). These are real linear combinations of interior sector weights. Keep all eight inactive patterns and all eight signed active patterns. Reflection positivity gives a refined matrix
\[
 \begin{pmatrix}G_{00}&H\\H^\top&K\end{pmatrix}\succeq0 .
\]
Here \(G_{00}\) denotes the binary submatrix with both \(i\)-bits zero. The cross block \(H\) is known exactly because a sole active leg on this wing has a recorded class. The both-active block \(K\) is unknown but \(|K_{ab}|\le (G_{11})_{ab}\) by nonnegative sector probabilities. For every real \(z\),
\[
 z^\top K z\le\sum_{ab}(G_{11})_{ab}|z_a z_b|
 \le z^\top\operatorname{diag}(G_{11}{\bf1})z .
\]
Replacing \(K\) by this known diagonal therefore gives another necessary PSD constraint on existing columns. Taking the active coefficient vector all ones and the inactive coefficients equal to negative Walsh characters of the other three bits gives 144 distinct extra rows in `split_cuts`. No new variables are required.

For a separation choose the unique vacant opposite uniformly, set the other three opposites to higher, and draw the eight bits independently and fairly. At the vacant opposite, when exactly one leg is active, make it fundamental if the other endpoint's bit two wings away is zero and higher otherwise. All binary matrices are zero or constant positive matrices, hence PSD. For \(\mathbf c=(0,H,H,H)\), take the negative parity of the opposite bit at the inactive endpoint. In units conditional on this \(\mathbf c\), the inactive-inactive term is zero, the two mixed terms sum to \(-1/2\), and the active-active upper bound is \(1/4\). The unnormalized upper bound is \(-1/16\). Thus even all 34 original PSD constraints miss some information in the 18-letter model.

### Connecting the positional law to the archived flag law

For fixed letter \(l\), ordered occupancy triple \(u\) and all-six-vacant flag \(d\), sum `4side` over its residual histograms. Equate it to

\[
 4\sum_{\substack{(c,a,b)\mapsto l\\v,d'}}
 U(0,c,a,b,(u,d),(v,d')) .
\]

The transverse order of the three other wings is the archived one up to reversal. The right side sums ordered atoms. Only the distinguished side is needed by mark exchange. `u_equations` supplies 120 distinct primitive equations from the 288 cells before symmetry. The code checks all ordered `U` keys, a nonuniform product example and a deliberately corrupted column. Distinct rows need not be linearly independent of old constraints.

## Conditional cube inequality on existing columns

Fix a distinguished wing and its vacant marked and opposite links. Their two temporal \(xt\) faces are vacant. Additional labels \(z\) may specify the other three parallel opposites, or **both** ordered signed histograms \(g,h\) in the archived `J` law. All these additional faces are also \(xt\) crossings. Retain unnormalized masses. Write \(T^z_{ij}\) for the cube integral with \(i\) active \(xr\) faces, \(j\) active \(tr\) faces and the other faces in those pairs vacant, where \(r\) is the transverse direction of the chosen wing.

Reflection in the \(x\) midpoint pairs the two \(tr\) interiors. Both \(xr\) faces and all conditioned \(xt\) faces are crossing kernels. The same holds with \(x,t\) exchanged. Each midpoint reflection combined with global conjugation restores every exterior sign and exchanges the appropriate interior pair. Swapping \(x,t\) and conjugating gives \(T^z_{ij}=T^z_{ji}\). These statements hold for each fixed assignment before summing to histograms. They use neither a transverse reflection of the exterior data nor positivity of every mixed entry.

Suppress \(z\) and write
\[
 T=\begin{pmatrix}r_0&x&z_0\\x&c_1&b\\z_0&b&d\end{pmatrix}.
\]
For each row the corresponding two-by-two Hankel matrix is PSD. This gives \(x,z_0,b,r_0,d\ge0\) and
\[
 x^2\le r_0z_0,\qquad c_1^2\le xb,\qquad b^2\le z_0d.
\]
No extra sign assumption on \(c_1\) is needed. The measured terms are \(p=r_0+2x+z_0,\ S=x+2c_1+b,\ O=z_0+2b+d\), with \(D_z=x+z_0\). In particular \(D_z^2\le pz_0\). Using \(b\le\sqrt{z_0O}-z_0\), for \(0\le k<1\) one gets

\[
 kS\le x+\frac{k}{1-k}b
 \le D_z+\frac{k\sqrt{z_0O}-z_0}{1-k}
 \le D_z+\frac{k^2O}{4(1-k)} .
\]
Summing over disjoint exterior events restores the original \(D\). Each event can use its own weight. Thus

\[
 \boxed{D\ge\sum_z\left(k_z S_z-\frac{k_z^2 O_z}{4(1-k_z)}\right).}
\]

For the archive take \(z=(g,h)\) over all 400 ordered pairs. Use \(p_z=J(0,0,0,0,g,h)\), \(S_z=\sum_{a>0}J(0,0,a,0,g,h)\), \(O_z=\sum_{a,b>0}J(0,0,a,b,g,h)\). The coefficient of \(S_z\) counts just one specified leg. Repeated compressed indices still count. The same reasoning works for fixed opposite labels in the positional model and the residual histogram in the compact model. A flag on exterior legs would require another proof because it changes under swapping \(x,t\).

`j_blocks` and `weighted_cube` return exact rational expressions. Use the result in the trial gain as the lower bound on \(D\), then clear denominators of the **whole** trial inequality. `best_grid` finds a maximizing grid weight by exact comparisons. A common weight is allowed, so the optimal conditional test cannot be weaker. Evaluated at the archived point on the grid \(k=0,.01,\ldots,.99\), the common and conditional right sides are respectively \(0.05127300952550\) and \(0.05194772502339\). The same point violates \(S_z^2\le p_zO_z\) in 212 ordered groups. These numbers are diagnostics, not a new certified objective.

For completeness the rotated Cauchy comparison also follows conditionally. Add the first two Hankel matrices and separately the last two. Their diagonal pairs are \((r_0+x,z_0+b)\) and \((x+z_0,b+d)\). The PSD Cauchy inequality on the first basis vector and the all-ones vector for each sum gives
\[
 p+S\le\sqrt{(p-D_z)(p+S)}+\sqrt{D_z(S+O)} .
\]
This implies all the corresponding Young inequalities within each conditioning event.

**Strict local separation.** Work in units of \(1/61\). Put mass 4 on four vacant opposites, with independent fair leg bits. For each choice of a single vacant opposite put mass 4 on the configuration where the other three have one common random fundamental sign. On the vacant wing both legs are active. On each remaining wing independently use the endpoint law \(\left(\begin{smallmatrix}1&2\\2&7\end{smallmatrix}\right)/12\). Every binary block is a sum of PSD tensor products. On a specified vacant opposite the aggregated \((p,S,O)\) equals \((1,1,5)\). The aggregate Hankel tests admit \((r_0,x,z_0,c_1,b,d)=(14,2,2,3,12,74)/20\), hence \(D=1/5\). The all-vacant opposite event alone has \((p,S,O)=(1,1,1)\). Taking \(k=1/2\) there and zero elsewhere gives \(D\ge3/8\). This demonstrates a strict improvement for the stated local tests. It makes no claim of feasibility for the entire archived program.

## Reproduction

Run from the workspace root with Python 3.10 or newer. The first command compares both the regenerated and the supplied sparse exports. Omitting its options runs an independent reconstruction. The examples need no original files. The archive option requires its original model files and results.

```bash
python3 -B fresh/blocks/audit.py --compare next --sparse next/sparse --archive archive
python3 -B fresh/blocks/examples.py
python3 -B fresh/blocks/extras.py archive
```

The matching text files record the runs. The scripts use integer or rational coefficients for every row and example. No new full-model solve or dual certificate is asserted here.

