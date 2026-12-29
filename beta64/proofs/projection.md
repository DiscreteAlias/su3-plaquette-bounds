# Projection review for the shared-link inequalities

For the even periodic Wilson lattice at $\beta=32/5$ and $L\ge4$, the formulas reviewed in `patch28.py`, `product28.py` and `retained28.py` follow from the [slab comparisons](slab.md).

## Normalized costs

Use the four disjoint three-link returns $G_i$ from the head of the central edge $e$ to its tail. Each path product pulls $L^2(SU(3))$ isometrically into the three-link Haar space. The four returns and $e$ use distinct links also at side four. A path carrying a fundamental coefficient has three exact fundamental or dual labels according to link orientations. Its matrix-coefficient subspace has dimension nine, even though the whole fine-label link space is larger.

With $e$ and the $k$ selected return paths initially vacant, the insertion projected on central $R$ produces one vector
$$
 v=\operatorname{Tr}\!\left(Q_R\bigotimes_i\rho_{\sigma_i}(eG_i)\right).
$$
Here $r=\operatorname{rank} Q_R=d_R\operatorname{mult}_{\sigma}(R)$. Independent path integrals give $\|v\|^2=r/3^k$ by matrix orthogonality and unitarity on $e$. The output eigenvalue factor is $\lambda_R t^{3k}$. For input mass $P$ and output mass $Y$ on the normalized vector with spectators unrestricted within the event, the raw demand satisfies
$$
 r t^k P\le D_R\le\sqrt{\frac{r P Y}{3^k\lambda_R t^{3k}}}.
$$
Thus $Y\ge 3^k r\lambda_R t^{5k} P$. Distinct sign lists are orthogonal by the exact labels on the three-link returns. Distinct central representations are orthogonal, and one vector already includes their full multiplicities. This verifies `charges`, including grouping by Dynkin height $0,1,\ge2$ and rounding down. For $k=1$ both signs together cost $18t^6$. The six-link boundary uses a unit vector on two returns, leaves $e$ unchanged, and has raw demand $3t^2P$. Its two orientations cost $18t^{10}$ for any exact middle input. Both constants use the lower enclosure of $t$.

These calculations also apply after weighting. Fix the selected subset and all opposite crossing bits. The active arms are forced vacant on input and occupied on output. The spectator arm weights on each half are the restriction of the same $x$ to masks containing the selected bits on output. The slab comparison holds on this quadratic form. For the upper estimate sum Cauchy–Schwarz with nonnegative weights $x_a x_b$ before squaring. A separate lower estimate on an unequal pair of arm masks is unnecessary. This yields exactly the simultaneous toggle of the three masks. The orbit mass divides by the number of distinct ordered images. Swapping the two arm masks leaves the same orbit, giving the off-diagonal factor two.

## Overlap bounds

Work in each exact output-label sector. A subset has at most one admissible sign list there. Its projector acts on one vector on the selected paths and central edge, tensored with the identity on untouched factors. For boundaries omit the central factor. Each normalized vector is invariant under independent gauge transformations at the two endpoints. Thus its one-path density is $I/9$ on the effective coefficient space by irreducibility under $SU(3)\times SU(3)$. The analogous density on an active central edge is $I/d_R^2$.

For supports $A\cup B$ and $A\cup C$ with common part $A$, the product norm is at most the product of the two largest Schmidt coefficients for the cuts $A|B$ and $A|C$. Indeed the map between the two ranges contracts their two reshaped unit vectors over $A$. For distinct equal-size subsets among at most four paths, either each has a single exclusive path or they are disjoint pairs. The former gives $1/9$. For disjoint product pairs sharing only a nontrivial central $R$, the latter gives $1/d_R^2\le1/9$. A block Gram matrix with $m$ identity diagonal blocks and off-diagonal norms at most $1/9$ has norm at most $(8+m)/9$. Ineligible paths only lower the count. This proves the single and fixed-size bounds with $m=n$ and $m=\binom nk$ respectively.

For singlet pairs, disjoint returns may give product norm one. These projectors are boundary projectors, possible only across opposite path signs. On a sign split $a\le b$, group the edges by the endpoint in the smaller class. Each group has norm at most $(8+b)/9$ by the preceding one-exclusive-path proof. Summing gives $a(8+b)/9$, largest at the balanced partition. This verifies `cap(n)` for boundaries and singlet pairs. In the joint fundamental test include $G_0=e^{-1}$ as an additional return. Both singles and boundaries then use the same opposite-sign rule on pairs, so `cap(n+1)` applies. This argument does not extend that cap to arbitrary higher products.

## Histogram and product price

The `J` histogram $g$ is based at $e$ and counts the other three parallels with the same orientation as the opposite crossing $c$, as in `graph/model.py`, `graph/extend.py` and `signed/law.py`. For $e=c=+$ a whole four-neighbor output histogram has $n=1+g_1$ eligible choices of $c$. Summing over $h$ forgets the other exterior. Summing over the two arms makes the marked output $n/4$ of the whole histogram mass by transitivity. The sum of the four rotated marked input costs is four times the given input cost, each at $9t^6$ for the positive sign. Therefore the marked output coefficient is $(8+n)/(9n)$ as coded.

For two equal signs the squared norms split as $1/3,2/3$ on the fundamental class and sextet. For opposite signs they split as $1/9,8/9$ on vacuum and octet. The vacuum raw demand is at least $t^2P$ and the total at least $9t^2P$. Adding $z\ge0$ times the vacuum test to the total and using weighted Cauchy–Schwarz gives exactly
$$
 2t^{10}\left[
 \frac{81}{1/(3t q_1)+2/(3\lambda_6 q_2)}
 +\frac{(9+z)^2}{(1+z)^2/(9q_0)+8/(9\lambda_8q_2)}
 \right].
$$
A family is dropped when its needed price vanishes. All chosen nonnegative $z$ are valid with lower spectral enclosures. The maximizing choice for the second term is $z=\max(0,q_0/(\lambda_8 q_2)-1)$. The extra factor nine in the reviewed choice can weaken the test. Individual pure branch tests with the same pooling and caps already dominate the combined price by Cauchy–Schwarz before any final downward rounding.
