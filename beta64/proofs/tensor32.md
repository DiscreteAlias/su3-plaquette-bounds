# A common tensor for the private paths

This argument concerns the isotropic four-dimensional Wilson measure at $32/5$, on an even periodic hypercube of side at least four. It uses the normalization, orientation, transfer and spectral hypotheses of the inherited [slab and transport calculation](live31.md), [axial Gram argument](path31.md) and [space-time interchange](leap30.md). It is an analytic argument with a separate exact arithmetic replay.

## The extension problem

Index the four spatial paths round a common link $e$ in cyclic order by bits $1,2,4,8$. A path uses two arms and one opposite link. Give the parallel crossings a common label $\omega$ including the central representation, the four neighbors and any specified remote parallel labels. At the two ends of the time interval, let $s,l$ be the four-bit occupancies of the four spatial faces. Let $a,b$ be the corresponding ordered four-bit occupancies of the right and left temporal arms. Write $A^\omega_{ab;sl}$ for the normalized integral with those labels. Summing and coarsening the parallel labels gives blocks indexed by central class $f$, opposite mask $d$, and optionally one or more exterior bits. The classes are vacuum, the two fundamentals, and the remaining representations.

For every such block of the one tensor, write $P=W_f(d)$ when the remote labels have been summed. The imposed conditions are
$$
 A_{ab;sl}=A_{ba;sl}=A_{ab;ls}=A_{sl;ab},\qquad
 [A_{ab;sl}]_{a,b}\succeq0,\qquad
 \sum_{s,l}A_{ab;sl}=P_{ab}.
$$
Indeed fix the parallel and spatial labels before the axial reflection. The crossing gauge and positive character kernels are the ones in the cited audits. Several faces meeting the same crossing give products of positive kernels. The specified temporal arms are reflected half-functions. Reflection, conjugation and space-time interchange give the displayed symmetries. These arguments require the same coarsening on interchanged faces. Unmatched entries can be signed. A spatial sum over a fixed parallel event is a nonnegative probability table in $a,b$.

For an insertion, keep its matrix indices open in the same integral until the contraction. In particular a private-path exchange is a reduced matrix element of the common slab state. The scalar array $A$ alone does not specify these matrix elements. They are retained as the real signed variables $z_{ij,r}(d,a,b,u,v)$ of live31, together with linear and positive matrix constraints relating them to $A$. Translations, both reflection directions, adjoints, changes in the choice of the marked path and sums over remote labels act on the same entries. See [the translated tests](translated32.md). A candidate for the full extension must pass all of the projections below. Infeasibility of a projection rules out the extension. Passing finitely many projections is insufficient to prove existence.

## Full pair exchange of indices

For a coefficient array $F_{sl;ab}$ symmetric in each pair, take a symmetric measured price $Y_{ab}$ and an array $K$ symmetric inside the pairs and skew when the pairs are exchanged. Test
$$
 D^{sl}_{ab}=F_{sl;ab}+K_{sl;ab}-Y_{ab},\qquad
 D^{sl}\succeq0\quad\text{for every }s,l .
$$
Then
$$
 \sum_{slab}F_{sl;ab}A_{ab;sl}\ge\sum_{ab}Y_{ab}P_{ab}.
$$
This follows by contracting positive matrices and canceling the skew term. All summations are **ordered**. Numerically the independent pairs are the 136 upper triangle positions of a 16 by 16 matrix. Their multiplicities are one or two. The independent skew coefficients number 9,180. A stored support has 9,316 integer entries. No grouping by vacancy count or independent choice of a matrix per pair is used in this projection.

In tensor32.py each price is in units of $10^{-12}$. Each profile $x$ has integer entries before division by $10^6$. Let $m$ be the largest squared integer entry in the group. Replay tests all 136 matrices of order 16 using the integer formula
$$
 m(K_{sl;ab}^{\rm int}-Y_{ab}^{\rm int})+
 10^{12}\sum_j v_j(s,l)x_j^{\rm int}(a)x_j^{\rm int}(b).
$$
Every leading pivot must be strictly positive. Replay restores $m/(10^{12}10^{12})$ on $Y^{\rm int}$ and an additional half for the sum of two end orientations when appropriate. The code checks positive definiteness by exact integer elimination. Numerical alternating projections only propose prices. An early numerical proposal divided by an off-diagonal multiplicity twice when estimating the smallest eigenvalue. The exact pivot check rejected it. Restoring the multiplicity in the proposal produced the verified supports used here.

## Two uses of this projection

For a vacuum central source the spatial coefficient on each active path $i$ is $v_i(s,l)=\mathbf1_{s\ni i}+\mathbf1_{l\ni i}$. Use the sum of the outer products of the temporal profiles with these coefficients in the full test. In the [common output Gram calculation](multipath32.md) replace $B_d$ by this new lower bound on $M_d$. Different source masks can feed the same output. A source mask occurs at most once in the sum. The code uses the **actual** signed exchange in three of the twelve saved rows and an upper comparison on its magnitude in the others. There are eleven distinct profile records, because one short example also occurred in the numerical list.

For a fundamental central input, choose any pair $i,j$ missing from $d$. Let $x$ vanish when a temporal mask meets either of those bits. The spatial coefficient for the corresponding exchange is
$$
 v_{ij}(s,l)=\mathbf1_{s\not\ni i}\mathbf1_{l\not\ni j}
 +\mathbf1_{s\not\ni j}\mathbf1_{l\not\ni i}.
$$
Writing $Z_{ij}(a,b)$ for the sum of the same transfers over compatible exterior labels, the lower comparison is
$$
 x^\top Z_{ij} x\ \ge\
 \frac{t^4}{2}\sum_{s,l}v_{ij}(s,l)\,x^\top A^{sl} x.
$$

Here is the reason for the two different missing bits. In the [constant-block proof](live31.md) the transported path modifies face $i$ at one end and face $j$ at the other. Replace exactly those two kernels by the constant Fourier blocks. In axial kernel order this is permitted since each difference is positive and the end indices are separate. Leave every unmodified scalar Wilson kernel intact. The ratio of transfer weights is $t^2$ and the two constant blocks cost $t^2$. The integral that remains has the chosen spatial label vacant at each of the two indicated ends. Average with the adjoint, keeping the real part. This gives the displayed $v_{ij}/2$. The arm weight $xx^\top$ makes the contraction positive before lowering the coefficient. For multiple pairs add the estimates **before** taking a single skew price. The same derivation applies conditional on parallel crossing labels.

For central class 2 add the sextet family and the adjoint. Lower their coefficients to the common lower endpoint $h$ of $\min(\lambda_6^4,\lambda_8^4)$. The contribution of all remaining central labels must be removed from this estimate on the combined class. The spatial operator for a pair lies between zero and the identity on slices. Its tail contraction is at most
$$
 \|x\|_\infty^2 \operatorname{sq}(6,0,0,0,3-|d|).
$$
Indeed sum the spatial labels, take the absolute maximum profile product against the nonnegative temporal probabilities, and drop the second vacant path condition. There are $3-|d|$ vacant opposite neighbors other than the first path. Code 6 in this table is the unresolved tail. Subtract the indicated correction for each pair. This is the same comparison as [the higher audit](open31.md) with a weighted arm profile.

All coefficients are rounded upward on the nonnegative columns before normalization. The difference of two columns represents a signed entry. Rounding is performed on those columns separately.

## Why this rules out arbitrary readjustment

The short verifier constructs the direct seven-link rows and one new full tensor row from the original instructions. The tensor row uses the two source masks $1$ and $2$ with profiles on $(2,4,8)$ and $(1,4,8)$. It tests 272 positive matrices. The two other main rows bound a nearby allocation and the two translated marginal allocations. eliminate32.py scales each row to unit maximum absolute coefficient, multiplies by the stored nonnegative integer weight and rounds upward on a common grid. It permits a further nonnegative multiple of each word cap to remove residual positive exchange coefficients. Once every added coefficient is nonpositive, removing the exchange columns can only increase the left side of a necessary inequality written as a nonnegative pairing. The resulting 136-column inequality is strictly violated by the original probabilities. Thus no selection of the omitted signed entries can restore feasibility.

The ratio of the sums on the two sides is a local diagnostic for this particular rearrangement. It has no direct relationship to a percentage gain in the physical estimate.
