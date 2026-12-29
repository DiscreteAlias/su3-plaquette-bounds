# Second reflection and leg projections

## Setup and notation

Use normalized Haar measure, $h(U)=\operatorname{Re}\operatorname{Tr}(U)/3$ and
$$
 c=\int e^{\beta h}\,dU,\quad v=e^{\beta h}/c,\quad
 v=\sum_i d_i\lambda_i\chi_i,\quad t=(\log c)'=\lambda_3,\quad
 \delta=t'/t,\quad u_L=E_\mu h(U_p),\quad y=(u_L-t)/\delta .
$$
Here $t\simeq0.447838218840818$ and $\delta\simeq0.137612404347648$. Thus the proposed inequality is $y\ge72t^6$. The proofs use the directed coefficient bounds at this coupling.

The cyclic square is $(e,a,c,b)$ in directions $(+x,+y,-x,-y)$ with table arguments $(e,c,a,b)$. Marks $e,c$ are opposite, as are legs $a,b$. Each mark has an exterior triple of parallel links. The lower and upper triples point oppositely, in the local orientations of the previous report `prior/SU3-Outputs-64.md`. Use $0,+,-,H$ for the vacuum, the two fundamental signs and all higher labels. The seven-label table $Y$ resolves $H$ into $6,\bar6,8$ and a remainder, with vacancy counts $k,l$ on the triples. The four-class tables $J$ and $R$ have, respectively, signed histograms in the order $(0,+,-,H)$ and occupancy masks in bent-straight-bent order. Their count projections agree with a common table $X$ and the wing interfaces. The three types of exterior indices have sizes $4,20,8$ for $Y,J,R$.

For fixed exterior data $r=(g,h)$ let $P^r_{ij}$ be the probability of $(0,0,i,j)$. Let $m^r_{AB}$ be the output mass of $(+,+,A,B)$ at the resolution in use. Put
$$
 \theta=3t^2,\qquad
 w_{iA}=\frac{d_A\lambda_i}{3d_i\lambda_A},\qquad
 W_{ij,AB}=w_{iA}w_{jB},\qquad A\subset3\otimes i,\quad B\subset3\otimes j .
$$
Within an output class add the weights of all reachable branches. Ordered channels remain separate even if symmetry gives them the same stored probability.

Write $K$ for temporal convolution, $\mathcal H$ for the transfer remainder, $Z=\operatorname{Tr}(\mathcal H K)$, $M$ for multiplication by the directed fundamental square trace, and $E^r_{ij},F^r_{AB}$ for the input and output projectors. To distinguish the amplitude from the positional table write
$$
 D^r_{iA,jB}=\frac{t}{Z}\operatorname{Re}\operatorname{Tr}
  (\mathcal H F^r_{AB} M E^r_{ij}K),\quad
 C^r_{ij}=\sum_{A,B}D^r_{iA,jB}.
$$
The first bond cut implies $D^r\succeq0$ and $C^r-\theta P^r\succeq0$ as matrices in the indicated leg indices at **fixed** $r$. The subtraction takes place only after summing the outputs. The projected trial vectors also give
$$
 (D^r_{iA,jB})^2\le P^r_{ij}W_{ij,AB}a^r_{ij,AB},
 \qquad a^r_{ij,AB}\ge0,\qquad
 \sum_{ij}a^r_{ij,AB}\le m^r_{AB}.
$$
The last inequality is simultaneous. The two vacant mark integrations each supply a factor $1/3$. The full color contraction on one leg intertwines left and right translations. Distinct input blocks give zero, and the normalized trace on one input block gives $d_A/d_i$. This establishes the orthogonality needed for Bessel's inequality, even for coincident output labels. See `review24proof/README.md` for the detailed audit.

## Second reflection

A second bond cut crosses the two legs. With $i,j$ held separately fixed it gives
$$
 \boxed{(D^{gh}_{iA,jB})_{g,h}\succeq0},\qquad
 \boxed{(C^{gh}_{ij}-\theta P^{gh}_{ij})_{g,h}\succeq0}.
$$
The matrices now act on exterior indices, one index for each side of the reflected square. They constrain exactly the amplitudes tested along the other axis. No joint PSD assertion on the tensor product of the two index sets is used.

Restore temporal gauge integration before projecting. Both present crossing legs must be projected before they are evaluated at identity. With crossing links fixed on the other slice, projection on $A\subset3\otimes i$ evaluates to the positive isotypic projector
$$
 d_A\int \overline{\chi_A(U)}(D^3\otimes D^i)(U)\,dU=\Pi_A.
$$
The second leg supplies its own projector. Factoring each into a sum of rank-one matrices makes the localized inserted term a sum of products of a half observable and its reflected conjugate. The exterior triples lie inside their respective halves, even at side four. Their reversed local orientations implement conjugation. Summing the complete output image first removes the projectors. The subtracted kernel is then $t(\chi_3-3t)v$ on the **spatial crossing square**. Its character coefficients are nonnegative at this coupling. The temporal kernels for $i$ and $j$ remain separate positive kernels. This is why the second comparison allows unequal leg inputs. The detailed index calculation and gauge choice are in `review24proof/second-cut.md`.

### Diagonal events and a three-mass test

For $g=h$ the second cut gives $C^{gg}_{ij}\ge\theta P^{gg}_{ij}$ for every ordered input. When $i=0,j=+$, with both exterior triples vacant, abbreviate the seven-label count pair $(3,3)$. The two possible ordered output weights are $1/(3t)$ and $2/(3\lambda_6)$. Cauchy–Schwarz gives
$$
 \boxed{Y(0,0,0,+)\le7Y(+,+,+,-)+17Y(+,+,+,6)}
$$
because $\theta^2-1/(21t)-2/(51\lambda_6)>0.00044178$. The ratios of left to right on the three assignments are approximately 3.792975, 2.773038 and 0.851398, respectively.

For all diagonal events the number of ordered individual tests is $4\cdot36+8\cdot9+20\cdot9=396$. The first two assignments fail 38 apiece, including eight in $Y$, four in $R$ and 26 in $J$. Simultaneous scalar allocation at each event gives $4+8+20=32$ further groups. Here 15 and 16 groups fail respectively, with plans for every other group. The last point passes all 396 individual and all 32 diagonal groups.

For a fixed unequal input define a symmetric upper envelope on exterior indices
$$
 B_{gh}=\sum_f\sqrt{P^{gh}_{ij}W_{ij,f}m^{gh}_f}-\theta P^{gh}_{ij}.
$$
For any nonnegative vector $v$ the second comparison implies $v^\top Bv\ge0$ by upper bounding each entry separately. This property is called copositivity. On two coordinates with diagonal values $A,C\ge0$ it means $B_{gh}\ge-\sqrt{AC}$. The 744 tests use one order of each distinct input pair after leg symmetry, giving $15\binom42+3\binom82+3\binom{20}2$. At `pointtied`, 236 include a failed diagonal and the other 508 pass. All 744 pass at `pointcross`.

For the new lower rows with two exterior indices, put $v=(a,b)$ on those indices and use the nonnegative multipliers $a^2,2ab,b^2$ for the three event entries. At each entry use any positive costs $c_f$. The inequality
$$
 2\sum_f\sqrt{pW_f m_f}\ \le\ \sum_f c_fm_f+p\sum_f W_f/c_f
$$
gives a linear upper estimate. For diagonal joint allocation all inputs instead share each $c_f$, and minimizing the payment for one scalar demand gives $\theta^2p/\sum_f(W_f/c_f)$.

### Joint prices for the two cuts

For a single fixed exterior resolution, take $G^{gh},S^{gh}$ PSD on the leg spaces. Take $H^{ij},T^{iA,jB}$ PSD on exterior indices. Define
$$
 B^{gh}_{ij}=G^{gh}_{ij}+H^{ij}_{gh},\qquad
 U^{gh}_{iA,jB}=B^{gh}_{ij}+S^{gh}_{iA,jB}+T^{iA,jB}_{gh}.
$$
Pair the four PSD comparisons and complete squares to get, for positive ordered output prices,
$$
 \sum_{g,h,A,B} c^{gh}_{AB}m^{gh}_{AB}
 \ \ge\ \sum_{g,h,i,j}P^{gh}_{ij}
 \left(2\theta B^{gh}_{ij}-\sum_{A,B}W_{ij,AB}
 \frac{(U^{gh}_{iA,jB})^2}{c^{gh}_{AB}}\right).
$$
