# Wilson SU(3) at six — independent review of the later operator arguments

## Findings

I found **no invalid necessary Wilson inequality in the later Path, Joint, Adjacent or Signed families**. I did find a **local nonextension of the Signed base point** visible in two inherited count tables. The five centered tables and the binary wing laws can be coupled at their specified interfaces. A common law on those same links that also realizes all the inherited count data is impossible for that point.

The scope is the normalized Wilson action at \(\beta=6\) on a four-dimensional periodic hypercubic lattice of even side at least four. I examined the transfer, insertion and reflection arguments, the later source generators and the interface with the earlier Star filter. The earlier Star metric, overlap and interval estimates and the LP dual sums require separate checks. This review is a mathematical argument with finite tests, not a formal verification.

## 1. A new local separator

Use the source order of the eight wing counts. All probabilities in the examples include a vacant mark. Write
\[
g=(N,F_{\rm leg}, F_{\rm opp}, K_o,K_a,K_3,H_{\rm leg},H_{\rm opp}).
\]
A sole fundamental or sole higher label means the other two wing links are vacant. Let \(P_g\) be the count mass and \(H_{0,h}\) the histogram mass of the four opposites in order \((0,+,-,H_2)\).

For \(g_*=(1,0,1,0,0,0,0,2)\), all eight legs are vacant. One opposite is vacant, one is a fundamental of either sign and two are higher. Therefore
\[
\boxed{P_{g_*}\le H_{0,(1,0,1,2)}+H_{0,(1,1,0,2)}.}
\]
Only event inclusion is needed. The exterior leg bits and grouped opposite labels already decide this event.

Signed's results/point.json uses the normalizing mass \(M=72000000000000100078500\). The indices are zero-based.

| Column | Meaning | Integer numerator |
|---|---|---:|
| 3232 | \(P_{g_*}\) | 251021392422857352000 |
| 3333 | \(H_{0,(1,0,1,2)}\) | 15384349055710296000 |
| 3336 | \(H_{0,(1,1,0,2)}\) | 15384349055710296000 |
| 6261 | \(N(0,0,00,(0,0,1,2))\) | 837742916710710000 |

The first entry exceeds the next two together by
\[
\frac{146835129540957840}{48000000000000066719}=0.00305906519876\ldots.
\]

A two-entry test uses transitivity and charge conjugation. In this count event, a fixed position is the unique vacant opposite with conditional probability \(1/4\). The two signs of the remaining fundamental then have equal probabilities. The two distinguished legs are vacant. Dropping the other leg restrictions gives
\[
\boxed{P_{g_*}\le 8N(0,0,00,(0,0,1,2)).}
\]
Here \(N\) is Adjacent's signed neighbor table. The excess is \(162879632726114448/48000000000000066719=0.00339332568179\ldots\). The argument can be written entirely with unnormalized masses and includes zero probabilities.

### Which common law exists

Signed p. 5 and src/law.py use compatible interfaces. Disintegrate \(Y,J,R\) over \(X\), then \(U\) over \(R\). Place the nonzero signed histogram entries in \(J\) on the occupied positions in \(R\). The vacancy counts give exactly the needed numbers of slots. Draw each side's exterior leg bits using \(W\) conditional on the mark class, central wing bits, opposite bits and exterior vacancy flag. The right-hand frame exchanges the central legs. The equations from \(U\) to \(W\) and symmetry supply both marginals. Zero-mass atoms require no choice. This realizes the five centered projections and both binary wing marginals.

The opposite histogram is already determined by \(J\) through its projection to \(N\) and the distinguished-position identities. But the \(P_g\)-to-\(W\) equation merges sole fundamental and sole higher classes. It loses precisely the distinction in the separator. The src/glue.py checks cover their stated centered interfaces. Calling the entire feasible vector one neighborhood law would overstate them.

The witness still supplies an upper bound for the **base finite LP**. It supplies no such bound for the final sweep, a program with these inclusion rows, or the physical mean. Omitting further necessary inequalities enlarges the relaxation, so this failure does not invalidate either lower dual.

### A complete small repair for this pair of count laws

For \(k=g_0+g_1+g_3+g_6\) vacant opposites and \(m=4-k\), the possible number of higher opposites ranges from \(g_7\) to \(m-g_2\). The \(K_a,K_3\) wings supply the undecided active opposites. For each nonempty proper integer interval \([a,b]\subseteq[0,m]\), require
\[
\sum_{g:\,k(g)=k,\,g_7\ge a,\,m-g_2\le b}P_g
\le\sum_{h:\,h_0=k,\,a\le h_3\le b}H_{0,h}.
\]
There are 30 tests. With equal total mass at each \(k\), these are sufficient to couple **these two count tables alone**. Send each \(P_g\) to any of its possible higher counts. The fractional matching criterion for a destination set compares its capacity to all source mass forced into it. Decompose the set into maximal consecutive intervals. Every source interval contained in the set lies in one component, so the interval inequalities imply every set inequality. Then sample the signed split conditional on the higher count.

| Supplied point | Failed intervals | Largest excess in probability units |
|---|---:|---:|
| Joint repaired | 4 | 0.0030633174 |
| Joint prior positive | 10 | 0.0009845527 |
| Joint positive near 0.314 | 9 | 0.0004608156 |
| Adjacent base | 2 | 0.0028177890 |
| Adjacent strong | 0 | 0 |
| Signed base | 7 | 0.0030593681 |

The largest Signed failure is at \((k,a,b)=(1,2,2)\). The first boxed row keeps just one source term of that test. I did not reoptimize with these inequalities.

## 2. Transfer, orientations and reflections

Put \(F=3\) and \(v=\sum_R d_R\lambda_R\chi_R\). At six the unnormalized coefficients \(A_R\) come from \(\exp(\chi_F+\chi_{\bar F})\). Every label occurs on a finite fusion path. All \(\lambda_R>0\), and \(\sum_R d_R^2\lambda_R=v(1)<\infty\) gives trace class per link. The differentiated absolute series converges by the same exponential majorant with a walk-length factor. The gauge average \(P\) commutes with \(K,M\) and all link isotypic projectors. Hence \(KP\ge0\), \(H\ge0\) and \(PH=HP=H\) with the stated transfer product. With \(X=H^{1/2}K^{1/2}/\sqrt{\operatorname{Tr}(HK)}\), the sector law is \(\operatorname{Tr}(X^*XD)\). Gauss invariance forces an invariant tensor in the product of outward labels at each vertex. Differentiating one normalized temporal face and using isotropy gives \(y=\mathbb E[\lambda'_R/(\delta\lambda_R)]\).

Restoring the cut gauge average, an oriented link \(i\to j\) projected to \(R\) supplies
\[
d_R\lambda_R\chi_R(g_{ij}(0)V_j g_{ij}(1)^{-1}V_i^{-1}).
\]
Here \(V\) is the temporal transporter. Reversing the link conjugates this factor. A selected label set sums the corresponding kernels, including infinite complements of finite sets.

For reflection \(x\mapsto1-x\), the interfaces cross the pairs \((0,1)\) and \((L/2,L/2+1)\) on every line. Their endpoints are disjoint even at side four. For fixed crossing links, gauge transformations at disjoint endpoints change the other Haar variables by measure-preserving translations and set those links to identity. Apply this to the gauge-invariant **complete** contractions. Each crossing character then pairs reflected tangential links by
\[
\chi_R(uv^{-1})=\sum_{ij}D_R(u)_{ij}\overline{D_R(v)_{ij}}.
\]
Products preserve positivity by tensoring the features, including for shared arguments. Off-plane selections use the ratio of projected weight to positive Wilson weight. A half-function paired with its reflected conjugate yields a nonnegative integral. Sums of positive crossing specifications are allowed.

Use cyclic order \(e,a,c,b\) with \(e\) along \(+x\). The minus sign in this table means edge reversal.

| Map | Image of \((e,c,a,b)\) before conjugation | Exterior action |
|---|---|---|
| \(x\mapsto1-x\) | \((-e,-c,-b,-a)\) | Reverses each parallel slot and exchanges the leg patterns on each side |
| \(y\mapsto1-y\) | \((-c,-e,-a,-b)\) | Exchanges \(u_i,v_i\) with reversed orientation |
| \(z\mapsto-z\) | \((e,c,a,b)\) | Reverses both triples' position order |

Conjugating the reflected half-function cancels the relevant edge reversals. The first map gives the leg matrices at fixed parallel data. The second gives the paired side matrices at fixed legs. In the signed histogram test \(u\) points along \(-x\) and \(v\) along \(+x\). Using the same physical orientation for both would require a dualization in the matrix index.

The two additional triples have transverse positions \((0,1),(-1,0),(0,-1)\) and \((1,1),(2,0),(1,-1)\). Even on the side-four torus the four relevant \(y\) coordinates are distinct. Both nine-link exteriors lie in their respective halves with no shared links. Thus either flag value is valid within a side index of the seam matrices. Under the \(x\) cut, a whole exterior vacant on its legs gives matched half-events. Its complement need not do so. The actual Signed flagged axial and insertion tests require both flags equal to one.

For a site cut, fix the two site planes and integrate the mirrored interiors. The plane measure is positive for projected vacancies (weight one) and unrestricted weights. The site, plane and vertex tests use these safe restrictions. The two outward collinear links are exchanged without edge reversal in the outward convention, so conjugating gives \(\Pr(r=i,\bar s=j)\) as in vertex_gram.py.

In the older upper forms only one mark label is refined. Replacing \(f_u f_v\) by \((f_u^2+f_v^2)/2\) within its self-pairing increases the form by a sum of nonnegative masses times squares. This gives the implemented diagonal relaxation of the unresolved block while keeping its actual one-sided cross entries.

## 3. Insertion maps and noncommutativity

Let \(T=K^{-1/2}M_\phi K^{1/2}D\) for diagonal input weight \(D\). The unaltered factors cancel. With a local input cutoff, changed links and their one-step fusion images are finite dimensional. For a diagonal output projection \(Q\),
\[
\operatorname{Tr}(X^*XQT)
=\frac{\operatorname{Tr}(H Q M_\phi K D)}{\operatorname{Tr}(HK)}.
\]
Only commutation with \(K\) and trace cyclicity are used here. \(Q\) generally cannot pass through \(M_\phi\). If \(QT=T\), Hilbert–Schmidt Cauchy–Schwarz bounds the squared pairing by \(\Pr(Q)\operatorname{Tr}(X^*X T^*T)\). The diagonal weight occurs once in the pairing and twice in the squared norm.

For \(U f(g)=\pi(g)f(g)\) and \(R_h f(g)=f(gh)\), \(U^*R_h U=\pi(h)R_h\). On scalar sector \(R\), the weighted map \(A=K_\ell^{-1/2}UK_\ell^{1/2}\) satisfies
\[
 A^*A=\sum_{J\subset\pi\otimes R}(\lambda_R/\lambda_J)\Pi_J,\qquad
 \tfrac13\operatorname{Tr}_{\rm color}\Pi_J=\frac{d_J}{3d_R}I.
\]
The second formula follows from Schur's lemma and the rank for multiplicity-free fundamental fusion. Thus \(r_R\) bounds the full square and \(m_R\) its normalized color trace.

A vacant mark expanded in orthonormal entries \(\sqrt3\,\pi_{ij}\) supplies a unit maximally entangled color vector with an untouched reference. It permits one normalized trace even for correlated path inputs. Reversing the path and dualizing the representation preserves the directed trace. The physical edges also reverse so their directed ratios and means are preserved. The two orientations in the real insertion have orthogonal marked outputs.

For the improved path, bound the final link by \(r_a\) before considering
\[
 B_{bc}=\tfrac13\operatorname{Tr}_{\rm color}(A_b^*A_c^*A_c A_b).
\]
This preserves \(c\) by the single-link identity. Right translation of \(b\) conjugates the inside by a constant color matrix, so the partial trace preserves \(b\) sectors. First \(B_{bc}\le m_b r_c\). For the other bound commute the scalar \(K_b^{-1}\) through \(A_c^*A_c\), and use \(\lambda_b K_b^{-1}\le r_b\) on the allowed scalar \(b\) labels in the fusion image of \(U_b\). This label restriction is preserved by \(A_c^*A_c\). At fixed \(g_b\), tracing the remaining conjugation by the unitary \(U_b\) leaves the color trace unchanged. This proves \(B_{bc}\le r_bm_c\). Taking the minimum on these blocks is valid. Inserting a middle projection in the full three-link chain would require a separate proof.

Averaging the two directions gives Joint's \(L\). Its reciprocal is the positive integral \(2\int_0^\infty e^{-(s_a+s_b)x}\,dx/(r_a r_b r_c)\), with \(s_a=m_a/r_a\) for Path and \(s_a=\min(m_a/r_a,m_c/r_c)\) for Joint, likewise for \(b\). At fixed \(c\) these are matching leg factors, with the same cutoff on both. For \(D=\mathbf1_{e=0,B}/L\), the square is bounded by \(D/t\). Reflection for the real insertion gives the pairing lower bound \(\sqrt{18}t\mathbb E D\) since \((h-t)v\) has nonnegative coefficients. This yields \(b_F\ge18t^3\mathbb E D\), including the zero case.

For the directed rows, if \(C\le A,B\) with \(A,B\) commuting diagonal bounds, add \(\epsilon I\), invert, average and invert again. This gives the harmonic mean, itself at most the geometric mean in the common basis. Take \(\epsilon\downarrow0\). No commutation of \(C\) with the upper bounds is needed. The resulting inverse cost factors across legs. The implemented tests select the same leg set on each half and include the unions of all allowed fusion targets.

The charge \(f_R=g_R-\mathbf1_{d\ge1}-.9436\mathbf1_{d\ge2}\) is nonnegative. Summing \(\mathbf1_{e=0}\sum f_\ell/V\) over the four choices of the mark counts a square with at least one vacancy once. In each path budget, fix one charging square and a different spectator. Disjoint classes can choose different best gains because the same nonnegative charge is spent on disjoint events. Overlapping groups receive separate budgets.

## 4. Directed coefficients and projected channels

In the expansion of \(\exp(\chi_F+\chi_{\bar F})\), write \(w_{kl}\) for the contribution of tensor powers \(k,l\) to \(A_R\). For the coefficient of \((\chi_F-3t)v\), the possible deficits are \(k=0,1\). When \(d(R)\ge4\), the image \((k+2,l-1)\) has weight at least \(l/[(k+1)(k+2)]\) times the original because \(F\otimes F\) contains \(\bar F\). These image sets are disjoint and the factors are at least \(2,1/2\). The two numerical comparisons in Joint p. 4 suffice. Duality covers the opposite sign. The low degrees are checked separately, with equality at the vacuum.

With two opposite vacancies, integrating their output matrix entries yields two independent contractions with coefficient \(1/3\) each. On an occupied input \(R\), summing the projected squared matrix entries gives \(d_J/d_R\), before the eigenvalue ratio. Thus the projected norm cost is \(v_{RJ}v_{SK}/t^2\), with
\(v_{RJ}=d_J\lambda_R/(3d_R\lambda_J)\).
The pairing lower bound \(3t\) times the source mass and separate channel Cauchy–Schwarz give
\[
3t^2\sqrt{s}\le\sum_{J,K}\sqrt{v_{RJ}v_{SK}p_{JK}}.
\]
The same contractions apply when the occupied inputs are equal cyclic leg labels and the marks are vacant. Equal labels ensure matched half-events. Positive weights summing to one give the linear rows. Enlarging output bins only weakens them. For a single \(+\) input and weights \(1/3,2/3\), the exact coefficients reduce to \(9t^5\) on the source and \(1,t/\lambda_6\) on the targets. The rounded values \(.121,1,3.108\) are safe.

### A needed clarification for signed exterior histograms

Starting from four vacancies, the directed \(F\) and adjoint insertions separately give \(d_T^2\lambda_T^6\) times input. Charge symmetry alone does **not** give equality between the two six-dimensional channels after fixing an arbitrary signed exterior histogram. The actual JHigher row needs only their combined mass.

Use \((\chi_6+\chi_{\bar6})/\sqrt2\). The relative summed coefficient is the conditional average of \(k(k-1)+l(l-1)-k-l\), at least \(d^2/2-2d\) for \(d\ge5\). For \(\chi_8=\chi_F\chi_{\bar F}-1\), multiplication by a character preserves coefficient order, and the directed estimates give at least \(3td/2-1\) at high degree. The low degrees are checked directly. The normalized sum insertion has pairing at least \(\sqrt2\,d_6\lambda_6\) times source. Its two output supports are orthogonal, so its squared norm still costs only \(\lambda_6^{-4}\) times source. Adding the disjoint adjoint target yields
\[
2\cdot36\lambda_6^6+64\lambda_8^6>.00162280.
\]
This argument works at every signed exterior used in the code. Joint's per-sign six-dimensional row uses only a vacancy count, which is charge invariant.

### Conditional use of the earlier filter

For a fixed fundamental input, the normalized projected map has factor \(3/\sqrt{d_j}\), since the other three Haar links give projected square \(d_j/9\). The Star comparison is a matrix inequality before averaging any sign, position or exterior. Its contraction survives arbitrary fixed projected parallel kernels by positive tensor product and matched exterior leg weights by reflection. A negative source sign uses conjugate local blocks while holding exterior data fixed. For a backward occupied mark one can rebase the loop there. This uses no conditional symmetry between the forward and backward sources.

The symmetric and adjoint targets of a fixed sign have opposite signs on the three other links. Enlarging both into \(H_2\) with those signs distinguished is safe. In the binary wing rows, sum over source signs before enlarging. The two actual symmetric labels are distinct, and the two adjoint outputs are distinguished by their other three links. This explains why the code can count the enlarged all-active higher event once. Applying an unconditioned scalar filter directly to arbitrary conditioned events would be unjustified.

## 5. Rotation and the one-channel inequality

Every parallel projected temporal face involved in rotation lies in the same unit \(x,t\) slab. Exchanging \(x,t\) reverses **all** such face orientations, including opposites physically pointing backward. Global charge conjugation restores the original parallel condition. The inserted spatial loop becomes a temporal face on one leg. With the convention above the exchanged loop traverses the temporal face of \(b\) in its forward sense before charge conjugation. Combining axial reflection and global conjugation exchanges the legs with fixed parallel data.

For \(\chi_\pi v\) the multiplier ratio in sector \(S\) is \(\sum_{J\subset\bar\pi\otimes S}A_J/A_S\). The sign convention is immaterial for the minimum over the two signs. For a charge-invariant condition their average gives \(3(t+\delta g_S)\). The code uses the latter only at vacant marks with the exterior vacancy count. Signed histogram comparisons use the former. No rotation row fixes an exterior leg flag.

For \(e=c=0\), the two independent color traces cost at most \(m_am_b/t^2\). Arithmetic averaging and leg exchange bound its expectation by \(\mathbb E_D m_a^2/t^2\). With one occupied parallel \(R\), put \(\lambda_R/\lambda_J\) on the target masses in weighted Cauchy–Schwarz. The inverse weights on the norm cancel the middle inverse multiplier. The middle map is now unitary. Bounding from either end and averaging gives at most \(\mathbb E_D Z_a/t\), \(Z=(m^2+r^2)/2\). Completing the square gives Joint (4) and (5).

For Joint (6) the output projection acts on \(\chi_F(gB)\chi_R(gA)\) at the common edge. It inserts the isotypic projector \(\Pi_J\) in the tensor trace, with the two loops based at the same endpoint and traversing \(g\) in the same sense. After crossing gauge fixing, the matrix spatial kernel is \(v(uv^{-1})\pi(uv^{-1})\), the operator \(UKU^*\). To diagonalize this order, use **left** translations \(L_hf(g)=f(h^{-1}g)\), giving \(UL_hU^*=\pi(h)L_h\). Its scalar sector \(S\) has the possible fusion eigenvalues, bounded below by \(\lambda_S/r_S\) with the dual-invariant maximum. This is an operator inequality, not a pointwise matrix comparison.

Tensor it with the open positive temporal \(R\) kernel. Contracting by \(\Pi_J\ge0\) preserves kernel order, since on a finite Gram sum one contracts a positive color matrix with a positive projector. The partial color trace gives \((d_J/d_R)I_R\). Rotating the replacement yields the pairing lower bound \((d_J/d_R)\mathbb E_D(1/r_a)\). A single channel's weighted norm is bounded by the positive sum over channels. Completing the square gives the prefactor \(t(d_J/d_R)^2\lambda_J/\lambda_R\). When a bracket is negative, nonnegativity of the target permits the same smaller positive prefactor.

### Infinite labels

The fusion-walk inequality \(W_{n+1}(J)\ge W_n(R)\), Jensen's inequality and \(d_J\le3d_R\) give \(r_R\le3(\nu_R+1)\). In the original positive integral, a single projected face is bounded in modulus by \(d_R^2\lambda_R\) times the vacant face. Thus
\[
\mathbb E[r_R^2\mathbf1_{d\ge35}]
\le9\sum_{n\ge35}(n+1)^2 6^n/n!<3\cdot10^{-9}.
\]
The squared mean of \(n+1\) was bounded by its second moment, and \(\sum_R d_R W_n(R)=6^n\). Truncating the two free legs gives convergence in the weighted Hilbert–Schmidt norm by domination with \(r_a^2+r_b^2\). The pairings converge by Cauchy–Schwarz, or by absolute summability of the projected temporal kernels. The rotation identity is used on the limiting unconditioned legs. Applying it at a finite nontrivial leg cutoff would introduce extra projections. The independent scalar check bounds the signed \(.0512\) row's omitted deficit by \(7.022\cdot10^{-11}\), below the \(10^{-9}\) allowance.

## 6. Row-source crosswalk and reproducibility

| Generator in the Signed archive | Principal checks |
|---|---|
| adjacent/src/model.py, identical to adjacent/joint/model.py | Full square symmetries only after summing \(k\). Path budgets, directed output unions, two opposite vacancies, leg forms, rotation, projection, charge slack and conditional filters agree with the arguments above. |
| adjacent/src/model.py, count and histogram rows | A distinguished wing produces its multiplicity in the four-position histogram. Tag rows count \(k+1\) input vacancies and at most \(3-k\) output positions. Dropping a spectator after excluding either high leg costs the stated three-position union term. Product forms count actual vacant and occupied legs within each opposite-status group. |
| adjacent/src/extend.py | Interchanging \(x,y\) at the starting vertex sends \((m,C,A,B,T)\) to \((B,A,C,m,T)\). The untouched transverse count stays at that vertex. Cube and vertex projections use the correct incidences. A single tail at a vertex requires the other five to fuse to degree at least three. Two or more tails are relaxed. |
| adjacent/src/gram.py and channels.py | Site restrictions, diagonal upper forms, actual paired counts, four-leg and cube cuts, and all positive channel weights use the cases proved above. |
| src/law.py, strength.py, strengthen2.py | Orbits describe one event per column except inherited orbit totals. The higher-turn test follows since just two of six outward marks can realize the vacancy pattern at a vertex with two occupied distinct axes. Sum over the two endpoints. Position-moment identifications use translations and signed transverse permutations, valid modulo any allowed side. |
| src/cuts.py, vertex_gram.py, minors.py | Actual matrices use the two reflected index conventions above. Flagged axial and insertion tests require vacant legs on both sides. Vertex restrictions are vacant or free. Any integer direction is valid, including those selected from negative determinants of a previous point. |

The companion scripts use Python's standard library. Run without optimization flags. The argument to the last command is the extracted Signed archive root containing results and adjacent.

~~~sh
python3 -B test_orientation.py
python3 -B test_scalar.py
python3 -B test_marginal.py /path/to/extracted/Signed
~~~

The matching text files record the runs. The orientation test constructs ordered edge endpoints for sides 4, 6, 8 and 10 and checks all 22 edges, plane endpoints, oriented spatial images and temporal exchange. The scalar test uses unrestricted monomial walks on \(\mathbb Z^2\) through order 112. At readout it multiplies by the Weyl denominator for eigenvalues \(x,y,(xy)^{-1}\) and takes coefficient \((p+q+2,q+1)\). This yields the character multiplicity by the alternant formula. The Taylor tail uses \(6^n/n!\). It checks the low-label constants, high-degree allowances and all three path gains using monotone dominance at fixed vacancy. The count test derives the count offsets from square orbits and weak compositions, verifies each normalization and checks all 30 interval rows. None of these scripts imports the archive's implementation.
