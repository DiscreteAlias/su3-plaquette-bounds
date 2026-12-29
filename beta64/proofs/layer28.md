# Seven-link inputs and outputs

## 2. Paying for one output on seven links

Here is the shortest test I would use to check the calculation by hand. Take the common edge $e$ in direction $x$. There are four disjoint outer paths of length three between its endpoints, one in each direction $+y,+z,-y,-z$. Fix two, straight or bent. Orient the two paths in the same direction as $e$. Write $V$ for all three path links trivial, $F$ for all three nontrivial. The central event $0$ is trivial, 1 is either fundamental and 2 is any higher representation. Denote ordered probabilities by $p_f(A,B)$. The same exterior data are held fixed throughout, with equal arm labels or a permitted positive reflection test as specified below. Define
$$
\begin{aligned}
 a_1&=18t^6p_0(V,F), &a_2&=18t^6p_0(F,V),\\
 a_3&=18t^{10}p_1(V,V), & b&=54t^{11}p_0(V,V),\\
 W&=p_1(F,F).
\end{aligned}
$$
Then
$$
 \boxed{W\ \ge\ b+\tfrac9{10}(a_1+a_2+a_3).}
$$
For example, take opposite directions and leave both unused paths vacant. On the 93,078-row assignment the available mass is $0.00057391149214$ and the requirement exceeds $0.00075530243380$. This test alone needs **1.31606 times** the available mass. The numerical example uses directed lower enclosures.

**Derivation.** Work in the common density operator on all seven links and the chosen exterior event. The first two costs require populations in the two single-face trace subspaces. The third requires a trace around the outside boundary. The last requires inserting both faces with the same sign and retaining the fundamental output on the common edge. Section 3 derives the costs. Each trace subspace uses the nine normalized fundamental matrix coefficients of a path product. Haar invariance makes the pullback from one link an isometry. The physical three-link word space can be much larger.

Orient all three from tail to head and use the exact Peter–Weyl sign **of the output coefficient on each oriented path**. A trace between two paths needs opposite signs. Two pluses and a minus, or their conjugates, admit at most two of the three matches. Their projector product has norm $1/9$ by contracting their common nine-dimensional maximally entangled leg. Ineligible path labels only decrease the bound. In the remaining sector used by the retained two-face fundamental, all three coefficient signs are the same. Its projector is therefore orthogonal to the three pair projectors. The sum of any two matched projectors has norm $1+1/9$. This proves the display even when the one-face reduced operators on the two faces have to come from the same state.

**All nonnegative weights for these four projections.** With $0\le w_j\le1$, impose
$$
81(1-w_i)(1-w_j)\ \ge\ w_i w_j \quad(i<j).
$$
Then $W\ge b+\sum_j w_j a_j$. In a matched pair the two-block Gram matrix has diagonal weights $w_i,w_j$ and off-diagonal norm $\sqrt{w_iw_j}/9$. The determinant test gives exactly the displayed conditions. The bound is sharp as an operator inequality for these projections alone, since any chosen two matches can occur together and the common-leg contraction attains $1/9$. The fourth projection can occur on its own. For an abstract output state with only these four lower population requirements, convex separation of the downward-closed set of attainable populations gives sufficiency as well. Adding the source states and the physical amplitudes requires further conditions.

Set $A=\max_j a_j$ and $B=\sum_j a_j-A$. The strongest such test is
$$
W-b\ \ge\
\begin{cases}
9(A+B)/10 & A\le B,\\
[81(A+B)-18\sqrt{AB}]/80 & B<A<81B,\\
A & A\ge81B .
\end{cases}
$$
At most one price can exceed $9/10$. Assign the largest price $w$ to $A$ and set both remaining prices to $81(1-w)/(81-80w)$. Maximizing on $[9/10,1]$ gives the cases. The rational comparison in the middle checks the sign first and then squares. The upper tests use ceilings for the three coefficients, so a pass also covers the true constants. This continuous family covers all weights for the specified tests on the spectator arms. It does not cover arbitrary signed amplitudes or all spectator tests.

## 3. How the lower costs arise

This section gives the normalization and the dependencies so the formulas can be audited apart from the optimizer. Use the previous transfer convention and the detailed slab proof. Write $K$ for temporal convolution, $H$ for the positive complementary slab and $E$ for a fixed spectator event. On the active edges take the reduction of $E K^{1/2}H K^{1/2}E/\operatorname{Tr}(HK)$. Each single-plaquette state is the partial trace of this same positive operator. In a **bare** insertion from word $w$ to $f$, the coefficient converting a bare multiplication matrix element in that state to the slab amplitude is $\sqrt{\Lambda_w/\Lambda_f}$ with $\Lambda_w=\prod_{i\in w}\lambda_i$. All common spectator factors cancel. The convention of multiplying a single insertion by $t$ introduces one additional factor $t$.

### The directed mean

At $\beta=32/5$ let $S$ be any irreducible SU(3) representation. The new spectral input is
$$
 \prod_{J\subset \bar3\otimes S}
 \left(\frac{\lambda_J}{\lambda_S}\right)^{d_J/(3d_S)}
 \ge t .
$$
Conjugation gives the other sign. Equality occurs at the trivial source. For 80,199 nontrivial labels of Dynkin height below 400, a directed integer walk with a degree-670 Taylor cutoff and a $2^{-3072}$ grid verifies a sufficient lower bound $2^{-18/16}>0.448$. For height at least 400, lifting to three strict integer coordinates and comparing retained determinant terms gives a bound above 0.46227. The finite and infinite proofs include the walk error, omitted shift mass, principal coefficient ratios and scalar inequalities. They apply at this coupling. The second analytic review found no defect. Independent human review would still be valuable.

Fix $k$ distinct spatial faces incident to $e$ on a time slice, $1\le k\le4$. Write each insertion as the trace in representation $\rho_i=3$ or $\bar3$ with the loop traversing $e$ positively. Project the output at $e$ onto $R$, with $e$ initially trivial. The full isotypic projector $Q_R$ on $\bigotimes_i\rho_i$ has rank $r_R=d_R m_R$ including all copies. After this projection, setting the crossing links to the identity leaves the spatial kernel
$$
 \operatorname{Tr}\!\left(Q_R\bigotimes_i\rho_i(G_i)\right)\prod_i v(G_i),
 \qquad G_i=U_iV_i^{-1}.
$$
The two sets of transverse half-link variables are $U_i,V_i$. Each marginal of $Q_R/r_R$ is $I/3$ by Schur's lemma. On a Fourier block $S_1,\ldots,S_k$, test the tensor of local Fourier projectors against this density and any unit test state on the $S_i$. The resulting weights are nonnegative, normalized, and have marginals $d_{J_i}/(3d_{S_i})$. Taking the weighted arithmetic mean of the products of spectral ratios gives at least the product of their directed geometric means. Thus the bare amplitude is bounded below by $r_R t^k P$ for source mass $P$. This step uses neither independence nor individually positive off-diagonal entries.

If the whole selected source is vacant, the image vector has squared norm $r_R/3^k$, by matrix coefficient orthogonality on the return paths. Its output spectral factor is $\lambda_R t^{3k}$. For its normalized projected population $Y$, Cauchy–Schwarz gives
$$
 r_Rt^kP\le\sqrt{\frac{r_R PY}{3^k\lambda_R t^{3k}}}
 \quad\Longrightarrow\quad Y\ge3^k r_R\lambda_R t^{5k}P .
$$
Different sign lists give orthogonal outer labels. Sum over sign lists and over distinct $R$ in the same measured class. For one face this gives $18t^6$. For two faces the three costs for shared classes $0,1,2$ respectively are
$$
18t^{10},\quad54t^{11},\quad(108\lambda_6+144\lambda_8)t^{10}.
$$
The factor $54$ comes from two like-sign choices, each with rank three and a factor $3^2$. For the six-link boundary the middle label is unchanged and can be arbitrary. The boundary multiplier has kernel $3\langle\Omega,(G_1\otimes\bar G_2)\Omega\rangle$ with $\Omega$ the unit invariant vector. Its marginals also equal $I/3$, giving bare lower amplitude $3t^2P$ and cost $18t^{10}$ for both signs. The first 184 two-trace price tests used a weaker combination detailed in the projection review. The frozen nonnegative parameter there is valid and suboptimal. Keeping it reproduces the original comparison. The direct branch tests remove the need to optimize that parameter.

### Several eligible faces

Use the ordered four-path record $(d,a,b)$ of four-bit masks indicating occupancy of opposite crossings, right arms and left arms. The stored probability is an orbit sum. Divide by the number of distinct images under the dihedral symmetries and arm exchange. Keep $d$ fixed at the target, and test the two arm masks with $x_a x_b$, $x\ge0$. For a chosen set of fully occupied paths, clear the same bits of all three masks on the source. Restrict the vector on each half to the selected bits. The slab comparison is valid on this quadratic form, and the upper Cauchy–Schwarz estimate uses its nonnegative entry weights. This justifies the aggregation even though a lower comparison on one unequal pair of masks is unavailable.

Let $n$ count fully occupied target paths. The projector bounds hold pointwise in exact label sectors. Distinct single-face projections have overlap norm at most $1/9$. A sum of $m$ projections with this pairwise overlap has norm at most $(8+m)/9$ by the block Gram bound. At fixed subset size $k$ one can take $m=\binom nk$ when any two choices differ by one path. For disjoint pairs with a nontrivial common representation use its maximally mixed $d_R^2$ coefficient space. For boundaries, including singlet pairs, split the signs into two classes and group the matching edges into stars on the smaller side. The bound is $\lfloor n/2\rfloor(8+\lceil n/2\rceil)/9$. Including $e$ as one more path gives the corresponding simultaneous single and boundary bound with $n+1$. The marked histogram calculation and the disjoint case are detailed in the review.

For a fundamental common output, the sum over **both** singletons and two-element subsets has a further restriction. If $p$ of the $n$ eligible path signs are opposite to the sign at $e$, at most $p+\binom{n-p}{2}$ terms can match. Its maximum is $\max(n,\binom n2)$. An eligible single and an eligible pair share only $e$, so the $1/9$ estimate still holds. This gives the 166 additional rows in stage U. Section 2's fixed-pair test uses the stronger orthogonality of the two sign sectors when only two paths are selected.

### Occupied central inputs

For a fundamental central input and one vacant outer path, the squared norm to output $R$ is $d_R/9$. Indeed, the lone open path averages its two endpoint colors independently and tracing either tensor factor of the coupling projector gives a scalar. With the extra factor $t$, the transfer factor is $1/\sqrt{\lambda_R}$. Retained sextet and octet demands $2\lambda_6$ and $8\lambda_8/3$ therefore force
$$
 p_2(F)\ \ge\ (6\lambda_6^3+8\lambda_8^3)p_1(V).
$$
More generally for weights $q_f$, support values $v_R$ and lower amplitude $A$, the output cost per input mass is bounded below by $A^2/\sum_R v_R^2 d_R/(9\lambda_R q_{f(R)})$, using only supports with positive prices on their nonzero outputs. Take the best for each sign and add, since their output branches are disjoint for a fixed input and the two input orientations have distinct return signs or central trialities.

For two vacant outer paths with a fundamental middle input $i$, use only the four nonnegative combinations in the second review. For $Q=\sum_R c_R Q_R$ acting on $\rho_1\otimes\rho_2\otimes i$, require the marginal on each $\rho_j\otimes i$ to equal $\kappa I$. The same Fourier expectation then gives $3\kappa t^2 P$ for the bare demand. The central input and the two path integrals give squared norm $r_R/27$. One way to see this is to trace out the two open paths and use endpoint invariance on the input coefficient space. The resulting operator is scalar. Its normalized trace is the dimension fraction of $R$ in the product of the three representations. The transfer factor squared is $t/(\lambda_Rt^6)$. The resulting price per source is
$$
 27t^9(3\kappa)^2\left/\sum_R\frac{c_R^2 r_R}{\lambda_R q_{f(R)}}\right. .
$$
For two equal positive insertions and input 3 the possible ranks are $1,16,10$. For input $\bar3$ they are $6,6,15$. The code takes the better available combination per input. Conjugation supplies the negative pair, with disjoint exact outputs after grouping over the input orientations. Crossed insertions are omitted here. A condition on the one-color marginal alone would be insufficient with an occupied central input.
