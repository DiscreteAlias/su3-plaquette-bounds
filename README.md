# Plaquette bounds for four-dimensional SU(3)

**Research draft for public review** · [Reproduction guide](REPRODUCING.md) · [Four-path argument](beta64/README.md) · [Mixed reflection at six](mixed6/README.md)

Consider the isotropic Wilson measure on a four-dimensional periodic hypercube of even side $L\ge4$. Use probability Haar measure, count each unoriented plaquette once and write $u_L(\beta)=\mathbb E[\operatorname{Re}\operatorname{Tr}(U_p)/3]$.

| Coupling | Conditional lower bound with a public replay | Open target, approximately | Evidence |
|---|---:|---:|---|
| $6$ | $u_L>0.47341199936331$ | 0.48544515497825 | [Regenerated certificates](beta6/README.md) · [Original five rounds](certificates/README.md) |
| $32/5=6.4$ | $u_L>0.50249267916273$ | 0.52776954201452 | [Complex-trace certificate](beta64/proofs/trace39.md#repricing-after-a-joint-lattice-fit) · [Analytic arguments](beta64/proofs/README.md) |

The verifiers reconstruct finite inequalities and check their arithmetic. Applying the results to the Wilson measure depends on the transfer, spectral, reflection and marginal arguments. **Those mathematical steps are open for review.** Neither row reaches the proposed target $t+72t^5t'$, where $t=(\log\int e^{\beta \operatorname{Re}\operatorname{Tr}(U)/3}\,dU)'$.

## Start here

From the repository root, Python 3.12 with assertions enabled can run these three checks using only the standard library.

~~~sh
python3 -B certificates/run_checks.py
python3 -I -B -S mixed6/check_tv.py
python3 -I -B -S beta64/run_checks.py --quick
~~~

For the current lower bounds, install NumPy as described in [REPRODUCING.md](REPRODUCING.md). The spectral checks and commands for each coupling are listed there. The two full multiplier replays are

~~~sh
python3 -I -B beta6/run_checks.py
python3 -I -B beta64/run_checks.py
~~~

At 6.4 the quick check evaluates five explicit inequalities. The full replay rebuilds the original model and all extensions through 170,833 inequalities, checks the lower certificates and exhibits violations by the original model's feasible vector. Neither coupling requires an optimizer for verification.

## A second approach through pressure

Write $p_L(b)=\log Z_L(b)/(6L^4)$ with the unnormalized Wilson weights. The [spectral comparison](pressure/pressure.md) and the conditional certificate at six give $p_L(6.4)-p_L(6)>0.19137815522468$. The [curvature comparison](pressure/curvature.md) raises that to 0.19183232080514. Using the color operators on incident faces in the [joint comparison](pressure/color_curvature.md) gives 0.19204366940588. Allowing the comparison coefficients to vary with the coupling raises this to **0.19204839537420**. The goal of 0.211108 is open. The same curvature estimate would already prove the plaquette target at 6.4 given an increment of at least 0.208496371.

A [finite-volume comparison](pressure/pointwise.md) gives pointwise intervals converging to the two one-sided pressure derivatives. [Including all smaller boxes](pressure/envelopes.md) brackets the infimum of the pressure increment over even $L\ge4$ within $3.87490/n$ using finite pressures through side $n$. The [inverse curve](pressure/inverse.md) converges uniformly in coupling with error below $11.04/\sqrt n$ on the restricted coupling interval. Differentiability of the limiting pressure at 6.4 is open. The analytic arguments are open for review. The checkers certify numerical constants. The required large partition functions have yet to be evaluated.

## Pointwise convergence of complete moment programs

The [two-copy argument](pressure/moments.md) exchanges one link at a time with an independent Gibbs sample. The combined action cancels on fully exchanged plaquettes. At fixed coupling and accuracy it gives a sufficient total polynomial degree of order $L^3$ for a complete finite-volume moment program. At 6.4 on side four, degree 35,920 suffices for error below $10^{-10}$ per endpoint. These programs have many more variables than the numerical certificates.

A [block with its incident faces](pressure/local_moments.md) covers every larger even periodic lattice. At a single coupling its lower and upper extrema converge to the two one-sided pressure derivatives. A strict lower certificate for one such block plus the finitely many smaller periodic boxes would suffice for a uniform bound. The [integrated version](pressure/envelopes.md) gives rational certificates enclosing the infimum of the pressure increment to width below $4/n$. These arguments are open for review. It gives no rate for the selected numerical rows and leaves the target values open.

## What changes at 6.4

Four spatial paths meet one marked link. Comparing paths separately can let each pair choose different cross terms. A common slab forces their projections to agree when a path is reflected or viewed from the other end. A [136-coordinate inequality](beta64/separators/incoming.tsv) eliminates the exchange variables and excludes a candidate at $u\simeq0.50291069438$, even when those variables can all change.

A [second candidate](beta64/README.md#what-the-witness-establishes) passes the original 131,138 tests at $u\simeq0.50295197378$. Its arm masks and corner bits admit an ordinary joint distribution. A [109-coordinate comparison](beta64/separators/tensor33.tsv) excludes it for every choice of hidden transfers at fixed measured coordinates. The demand exceeds the supply by 5.86%. A [three-entry check](beta64/separators/minor33.tsv) also suffices. A required two-by-two reflection matrix has negative determinant. Neither candidate gives an upper bound on the physical plaquette.

Repricing 10,836 directions from six at $32/5$ finds 378 further violations of this assignment. The [expanded calculation](beta64/proofs/repricing33.md) includes the two earlier unpriced exclusions and new inequalities for conditional arm probabilities, shared output masses and signed transfers. It lifts the certified floor from 0.50138151809077 to 0.50222392044256. One search freed every multiplier on 158,984 inequalities. Two partial refits tested 830 additional principal-minor comparisons and then 987 [updated directions](beta64/proofs/repricing33.md#updating-two-coordinate-directions). Whether different marginals could attain the rejected value remains open.

The [cube extension](beta64/proofs/layer34.md) tests all six faces on the same twelve links. Three [conditional comparisons](beta64/proofs/cube34.md) exclude the old assignment for any choice of the 144 cube probabilities at fixed neighboring marginals. A [separate example](beta64/proofs/cubeall34.md) passes every individual face profile and fails when all six populations share one output state. The [unrestricted refit](beta64/README.md) lets all marginals, cross terms and prices change together on 165,453 inequalities. It improves the earlier partial cube bound of 0.50224126856269.

The [small moment tests](beta64/proofs/layer35.md) add 5,380 rows using the same coordinates. An exact [local example](beta64/proofs/coherent35.md) passes the older cube tests and fails after the transition between vacuum and trace is included. The [two-node proof](beta64/proofs/paired35.md) explains why checking all scalar boundary measurements separately can miss a joint obstruction. A [one-face moment program](beta64/proofs/boundary35.md) keeps all seven axial labels together with matrices of order at most 50. One row of the refit forces the total absolute change in the rounded trial’s vertex masses above 0.001. The [refit with every price free](beta64/data/blockprice35.zip) on 170,833 inequalities raises the conditional bound from 0.50234085921456 to 0.50248147720298.

The [exact benchmark](beta64/proofs/benchmark36.md) puts the minimum of the 170,833-row relaxation below 0.50248153281360. Its rational point satisfies every row and fails the simultaneous moment program in the odd sector. This upper endpoint is specific to that relaxation.

The [archived refit trial](beta64/proofs/follow35.md) passes the two separate matrix tests at contacts 0.20 and 0.55. A joint test excludes it even after total changes of up to 0.00028 in the vertex masses. The [joint refit](beta64/proofs/solution36.md) allows all earlier variables to change while both parity sectors share the same vertex masses. Its minimum lies strictly between **0.50248342584122 and 0.50248348788262**. The lower endpoint beats the previous relaxation's upper endpoint. The new upper endpoint limits this one-face method alone. It gives no upper bound on the physical plaquette.

The [same bracket holds for the exact exponential](beta64/proofs/exp36.md). The four one-face observables even admit a continuous positive definite matrix density at the new feasible point. It satisfies moment positivity at every order. Further progress past the upper endpoint requires additional information about the state. A [two-by-two test on opposite faces](beta64/proofs/opposite36.md) already excludes this point. The squared cross term is over 2.70 times the product of the diagonal terms. The [two-face calculation](beta64/proofs/two37.md) keeps every mixed product of the four measured functions and raises the conditional floor. The [full refit](beta64/proofs/two37.md#full-joint-refit) proves that the minimum rises by more than 0.00000117189154 even with all earlier variables free. Its price is checked on the entire continuous square.

The [two-face witnesses](beta64/proofs/two37.md#measuring-the-change-in-the-minimum) put the minimum strictly between **0.50248465977416 and 0.50248478340765**. The gain over one face lies strictly between **0.00000117189154 and 0.00000135756643**. These intervals concern the relaxations. The upper endpoint is supported by one measure that supplies mixed moments at every order, so adding further orders of the same positivity tests cannot take the lower bound past it.

A [three-face square](beta64/proofs/third37.md) fails at both two-face witnesses. At the tighter point the squared cross term exceeds the Cauchy–Schwarz limit by more than 1.265%. The [joint four-face program](beta64/proofs/plane38.md) matches all 256 ordered products in 55 symmetry classes. Its 113 checked inequalities each reject both points. The first excludes a normalized vertex neighborhood of radius 0.0013213712 in $\ell^1$ around the tighter witness.

The [continuous four-face price](beta64/proofs/plane38.md#simultaneous-readjustment) proves **a strict gain above 0.00000048869360** over the two-face minimum. Both opposite pairs and all axial cross terms use the same measure. This comparison uses the two-face upper endpoint.

The [four-face feasible point](beta64/proofs/plane38.md#measuring-the-increase-after-readjustment) puts the minimum strictly between **0.50248527210125 and 0.50248701648371**. The gain over two faces is strictly between **0.00000048869360 and 0.00000235670955**. Both upper endpoints concern relaxations alone.

One [square using the imaginary part of a trace](beta64/proofs/phase38.md) excludes the four-face point. Its squared cross term exceeds the Cauchy–Schwarz limit by more than **57.35%**. The [joint complex-trace comparison](beta64/proofs/trace39.md) proves that including the complex data on the four faces increases the minimum by **more than 0.00000566267902**. The effect of the single square alone is unknown.

The [three overlapping planes](beta64/proofs/overlap40.md) share a single law on the marked link and the six return paths. All four earlier matrix measures fail an overlap test. A replacement law preserves the best earlier assignment, and two refits give **0.50249267916273 < local overlap minimum < 0.50591444607795**. The stronger local program still cannot reach the target. Its new witnesses [fail a conditional Haar test](beta64/proofs/overlap40.md#a-further-shared-link-test). The physical target remains open.

## What changes at six

The [first reconstruction](beta6/README.md) reached $0.47305255540046$, independently clearing the earlier threshold $0.47301626454220$. A second fit uses 10,836 new directions selected against trial solutions, including joint reflection and space–time comparisons. It reaches $0.47341199936331$. Both certificates are checked from the same underlying probability tables. For each, two integer checks agree through 17 decimal places after charging positive residuals. The original [nine-page note](certificates/Lunars-SU3-Shared-Outputs.pdf) covers the earlier bound $0.47236974610408$.

The original [analytical review](certificates/review/analytic/review.md) and the five-round certificate are preserved. A separate [mixed-reflection test](mixed6/README.md) gives a quantitative obstruction to repairing an example by changing the six-face table alone. The two projected distributions must move by a combined total variation greater than 0.05531930. This is a statement about that example and a specified set of tests.

### Shared outputs in the original certificate

A marked square can reach the same output event through different input representations. A lower bound that compares each input with that output separately can use the same probability twice. The [simultaneous comparison](certificates/review/analytic/simultaneous.md) counts each physical output once.

For a fixed exterior, write $p_{ij}$ for the probability of parallel marks $i,j$ with both transverse legs vacant. Use $P_{ij}$ when both legs carry the positive fundamental. The labels $0,+,-,H$ denote the vacuum, fundamental, conjugate fundamental and remaining representations. One consequence at coupling six is

$$
p_{0+}+p_{0-}\le 20\left(P_{+,0}+P_{+,-}+P_{+,H}\right).
$$

An earlier point passes every one of the 6,400 four-label matrix tests but violates this inequality on 11 exteriors. See [the exact test](certificates/simple.py) and page 4 of the note.

### Limits of the original coupling-six relaxation

Put $h(U)=\operatorname{Re}\operatorname{Tr}(U)/3$, $t=(\log\int e^{\beta h}\,\mathrm dU)'$ and $y=(u_L-t)/(t'/t)$. For the relaxation defined on page 9, the certificate and a separate feasible point imply

$$
0.32456816706871 < \inf y_{\rm rel} < 0.346704177054
< 72t^6 = 0.409721282008\ldots .
$$

The feasible point rules out deriving the full target from these constraints alone. It gives **no upper bound on the physical plaquette**.

## Review and context

This work was developed with AI assistance. The arithmetic checks share parts of the model generator. The results have no external peer-review or proof-assistant certification. Please distinguish a failure of the finite replay from a gap in the analytic reduction. In particular, the orientation of the reflected open paths, the shared output charges and the transfer to conditional arm matrices merit scrutiny.

[Guo, Li, Yang and Zhu, *Bootstrapping SU(3) lattice Yang-Mills theory*, JHEP 12 (2025) 033](https://doi.org/10.1007/JHEP12(2025)033) give relevant plaquette bounds using a Wilson-loop bootstrap. This repository makes no claim of priority or improvement over their numerical bound. A comparison requires matching normalizations, volumes and the scope of each certificate.

Issues with a concrete analytic gap, a failing example or a reproducible discrepancy are welcome. For the first, please identify the equation and the orientation or label convention. For a failed replay, include the commit, Python version, command and first failing check.

For updates to the numerical results, see [saving a reproducible checkpoint](CONTRIBUTING.md).
