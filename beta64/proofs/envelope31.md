# A common upper bound from several observations of the same swap

Assume the slab and signed comparisons in `swap31.md`. This argument matches the actual transfer amplitude across an arbitrary common refinement of measured labels, including spectator arms. It prices just the measured marginals. No joint-state extension is asserted.

## Geometry and the conditional entry

Fix bit 1 as the active path. On the other three near paths fix either the count $k$ of vacant parallel links or their exact occupied mask $d\subseteq\{2,4,8\}$. With a count, use four observed partitions. They are the ordered near and far vacancy counts in seven, the two ordered triples of parallel occupancy in R, the two signed histograms in J, and the near wing masks in W. With a fixed mask, use R and W. The near triple in R is in cyclic order after the chosen path, so its bits map to $2,4,8$ in order. This is the marginal used by the inherited table generator. All these labels are events on links disjoint from the active square. They admit a common refinement since exact link representation projectors commute. When the remaining links of a second face are retained before tracing, conditioning and then summing gives the same matrix element by partial trace. A translated copy uses the same ordered convention.

Use a channel $j$ from the signed calculation and one of its real transfer entries, denoted $D$. For $j=0$ the low entry is the signed swap divided by three. For $j=1$ the low entry goes to the alternating branch. The two high entries go to the octet and sextet. Sum over both input signs with conjugate insertions. In a joint cell $\omega$ let $p_\omega$ be its source probability with $e$ fundamental of either sign and the other three links vacant. Let $y_\omega$ be its exact output probability, retaining the branch and the three path signs. The Cauchy inequality for the actual transfer gives
$$
 D_\omega\le\sqrt{Kp_\omega y_\omega},\qquad K=A_j\text{ or }B_j.
$$
This follows on each sign separately and after summing signs by Cauchy. Equivalently the signs are a further refinement. On signed histogram cells use the negative insertion on the charge conjugate event so both contributions have the same ordered label index after conjugation. R and seven are unchanged by conjugating the spectators. This accounts for the factor two on the displayed positive-insertion probabilities and on signed lower bounds in the code. The W cells already sum both signs.

## Joint Young inequality

For each partition $m$, cell $u$, assign two nonnegative rational prices $a_{mu},b_{mu}$. Impose
$$
 4\left(\sum_m a_{m u_m}\right)
   \left(\sum_m b_{m u_m}\right)\ge 1
$$
for every tuple of labels, including tuples incompatible with the geometry. Let $p_{mu}$ be the measured source and $Y_{mu}$ any upper bound on the branch mass in that cell. Young's inequality on the refinement followed by summation gives
$$
 \boxed{\displaystyle D\le \sum_{m,u}
     \big(a_{mu}Kp_{mu}+b_{mu}Y_{mu}\big).}
$$
This prices the same transition on all partitions. Independent choices of a favorable unmeasured entry on each partition would not justify the refinement step.

To check all tuples, take the lower convex boundary of each finite set of price pairs and add the boundaries successively, retaining only the lower boundary of pairwise sums. A point dominated in both coordinates by another cannot decrease the minimum product after any nonnegative translation. Likewise a point above a segment between a northwest and southeast point cannot decrease the minimum. On that segment the translated product is concave because the two coordinates have opposite slopes. Its minimum is at an endpoint. This proves the pruning rule used in `hull`. The final product check uses integers with scale $10^8$.

The search proposes prices by the identity
$$
 \sqrt{P Y}=\tfrac12\int_0^\infty\min(P/t^2,Y)\,dt\quad(P,Y\ge0).
$$
On each interval, choose one partition and either term at every cell of that partition. The integrals are linear in the two observed masses. Numerical choices do not enter the acceptance proof. The integer product test stands alone.

## Upper bounds on each output branch

The count table records the exact branch. For R and J a high output is contained in a merged high label. One may subtract the compulsory mass $h_{1-j}^2p_{1-j}/B_{1-j}$ of the other exact high branch by the retained comparison with fixed parallel spectators. The two outputs are disjoint at the central link and have the same three positive private labels. The subtraction is optional on each cell.

For W write the source masks as $(u,a,b)$ with the active bit clear. On the target the bit is set in all three masks. The upper branch mass is the W target cell with central class $0,1$ or $2$ as appropriate. Optional subtractions are used only at $a=b$, where the axial comparison is a scalar. For the alternating output one may subtract $18t^6$ times the vacuum source mass. Indeed the vacuum trace produces a central sign matching the three cyclic private signs, while the alternating output has the opposite central sign. For either high output one may subtract $(72\lambda_6^6+64\lambda_8^6)$ times the vacuum source mass and $h_{1-j}^2p/B_{1-j}$ from the other high branch. The first term has private sextet or adjoint labels. The other two channels have fundamental private labels and different central representations. This is the same disjointness argument as in `reserve31.md`. No axial sign on a mismatched pair is used.

## Rows

For each admissible support the sum of low and high bills with relative weight $\gamma$ covers $L$ times the total input mass. The high bill alone covers $h_j$ times that mass. These are the direct tests. Independently one may compare a low or high bill with the sum of the corresponding lower bounds $x_j,w_j$ in `swap31.md` on any applicable parallel partition. The latter use that partition only for the lower bound. Exact replay checks every price, computes the rational bills with conservative spectral constants, combines duplicate columns and rounds coefficients upward on the $10^{-12}$ grid.
