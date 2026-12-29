# Audit of the occupied-link Wilson comparison and a two-face extension

Assume the isotropic Wilson measure at $\beta=32/5$, with Haar probability and an even periodic hypercube of side at least four.

Here are the two useful bounds in a normalization that distinguishes them from a density matrix expectation. Let
$$
 \mathcal B_E(M)=Z^{-1}\operatorname{Re}\operatorname{Tr}(H M E K),\qquad
 P=\mathcal B_E(1).
$$
Use multiplication by an **unnormalized** fundamental trace for each $M$. Take two distinct spatial plaquettes sharing an $x$ edge. Write $M_1,M_2$ for their traces, $M_R$ for the trace around their six-edge boundary. Both straight and bent pairs are allowed. At an exact input event $E$ with equal transverse labels on the two halves in cyclic orientations, the conclusions are
$$
 \boxed{\mathcal B_E(M_R)\ge3t^2P,\qquad
 \mathcal B_E(M_1 M_2)\ge
 3t\left(\mathcal B_E(M_1)+\mathcal B_E(M_2)\right)-9t^2P\ge9t^2P.}
$$
The boundary can use either orientation. Each factor in the product can independently use either orientation. For the boundary the convention $D_R=t\mathcal B_E(M_R)$ gives $D_R\ge3t^3P$. For the product the convention $D_{12}=t^2\mathcal B_E(M_1M_2)$ gives $D_{12}\ge9t^4P$. The middle edge can have any input label, remains fixed for the boundary and must have its complete fusion image summed for the product. I also obtain the same inequalities as quadratic forms in the pair of half-leg labels. The proof of the boundary comparison uses the [geometric mean inequality](geometric.md).

## 1. Transfer normalization

Use a four-dimensional periodic isotropic hypercube, even side $L\ge4$, Haar probability and single-face weight $v=e^{\beta h}/\int e^{\beta h}$ with $h=\operatorname{Re}\chi_3/3$. Put $F=3$, $\chi=\chi_F$, $x=16/15$ and $C_S=[\chi_S]e^{x(\chi+\bar\chi)}$. Positive tensor multiplicities give $v=\sum_S d_S\lambda_S\chi_S$ with $\lambda_S=C_S/(d_S C_0)>0$ and $\sum d_S^2\lambda_S=v(1)$. Conjugation gives $\lambda_S=\lambda_{\bar S}$ and $t=\lambda_F$. On spatial-link $L^2$, let $K$ be the product of convolutions by $v$, $W$ multiplication by all spatial face weights, $P_g$ the site gauge average. Integrating temporal links on a slab gives $KP_g$, since each is the Haar variable matching one site across slices. The bounded $W$ and positive trace-class $K$ commute with $P_g$. In the temporal trace this gives
$$
 H=P_g W^{1/2}(W^{1/2}KW^{1/2})^{L-1}W^{1/2}P_g\succeq0,\qquad Z=\operatorname{Tr}(HK).
$$
The normalized link projectors commute with $K$ and $P_g$. No commutation with $W$ or $H$ is needed.

Let $E_0$ fix an unchanged exterior event on links outside the chosen subsystem, $E=E_0\Pi_w$ a word input, and $E_0\Pi_f$ an output. Then
$$
 R=Z^{-1}\operatorname{Tr}_{\rm out}(E_0K^{1/2}HK^{1/2}E_0)\succeq0,\qquad
 P=\operatorname{Tr}(R\Pi_w).
$$
For $T_{fw}=\Pi_f M\Pi_w$ and $\Lambda_i$ the product of the $\lambda$'s on the selected links,
$$
 Z^{-1}\operatorname{Tr}(H E_0\Pi_f M\Pi_w K)
 =\sqrt{\Lambda_w/\Lambda_f}\operatorname{Tr}(RT_{fw}).
$$
Indeed $K^{1/2}T_{fw}K^{1/2}$ has factor $\sqrt{\Lambda_f\Lambda_w}$ times the unchanged exterior convolution, while $T_{fw}K$ has factor $\Lambda_w$ times that same convolution. This proves the direction of the ratio even when all four or seven links carry nontrivial input representations. In particular, the new matrix tests can use one $R$ for both face insertions, their product, and the boundary, for the same unmodified exterior. One must expand each transition with its own ratio. Summing all projected outputs in the original trace gives $\mathcal B_E(M)$. Generally it does not give $\operatorname{Re}\operatorname{Tr}(RM\Pi_w)$.

## 2. Reflection and fixed exterior

Take $x$ as the first spatial coordinate and reflect $x\mapsto1-x$. Both planes at $1/2,L/2+1/2$ are used. On the original slab the changed temporal kernel at fixed time links $q$ is
$$
 \left(E_0\Pi_f\right)^{(X)}
       [M(X)(E K)(X,q\cdot X')]
$$
with the spatial $W(X)$ still outside that output projection. This follows by restoring each gauge average, which commutes with the insertion and the projectors. Haar convolution projectors commute with left and right translations of their links. The complete integrand is covariant before the $q$ integral and invariant under independent endpoint gauge changes on the spacetime links. Thus one may apply the current output projectors first, then fix all links crossing both planes to identity by endpoint gauges. Their endpoint sets are disjoint, including when $L=4$. At fixed crossing variables Haar measure on every other link is unchanged. Each ordinary crossing face now contributes a positive kernel $v(UV^{-1})$ in corresponding half variables. Orientation reversal preserves positive definiteness. Interior Wilson factors are paired identical real weights on the halves.

An exact input on any unmodified $x$ crossing replaces its temporal face by $d_i\lambda_i\chi_i(T_R T_L^{-1})$ or its complex conjugate. Both are positive kernels by expansion in matrix entries. Their products remain positive even with repeated half variables. This covers arbitrary fixed signed marks and all six parallel spectators of the one-square argument. It also covers additional parallel spectators or neighboring $x$ crossings in the two-face argument. Disjoint unions of assignments add with nonnegative weights. No equality of the two histogram labels, or of two opposite crossing labels, is required. A retained crossing is treated separately in Section 3.

For each distinct transverse link on the right let $U$ be the present variable and $T$ its transported temporal neighbor. An input label $a$ supplies $k_a(U,T)=d_a\lambda_a\chi_a(UT^{-1})$. The left link has the reverse cyclic orientation and reflected variables $V,S$, giving $\overline{k_b(V,S)}$ for its own input label $b$. This is the crucial fact for occupied legs. After summing the entire transverse output image, multiplying the right half integrand by $\sum_a z_a k_a$ and the left by its reflected conjugate gives the desired quadratic form. For two faces, use $\sum_{a_1,a_2}z_{a_1a_2}k_{a_1}k_{a_2}$. Any real coefficients are allowed for a PSD comparison. A scalar bound for one entry follows when the two half indices match. Using unequal transverse labels without a quadratic form would require extra justification. A negative orientation can be handled by conjugating all exact representations, including those of every spectator, before applying the positive formula.

The conventional table reflection interchanges the two leg inputs and leaves fixed directed $x$ crossings unchanged after global conjugation. These two reversals cancel on the crossings. The cyclic legs are interchanged with their original stored names. In particular the mixed terms can be priced with transposed bills. The lower PSD statement alone need not give an entrywise sign.

## 3. Retained kernels and the transpose

Write the one-square trace as $\operatorname{Tr}(U c V^{-1}e)$, where $U=a$ and $V=b^{-1}$ have the same transverse direction. An $e$ input $i$ supplies $\chi_i(e T_R T_L^{-1})$ up to the common positive scalar $d_i\lambda_i$. Retain $e\to B$ and sum all other outputs. Projecting before identity evaluation replaces the pair $e_{\delta\alpha}\rho_i(e)_{uv}$ by $(Q_B)_{\delta u,\alpha v}$, the ordinary projector onto $B\subset F\otimes i$. With $G=UV^{-1}$ the matrix coupling the two temporal half features is therefore
$$
 [H_B(G)]_{v u}=\sum_{\alpha,\delta}G_{\alpha\delta}(Q_B)_{\delta u,\alpha v}.
$$
For retention at $c$ the temporal factor is $\chi_j(c S_L S_R^{-1})$ and the contraction reads $\sum_{\gamma,\beta}(V^{-1}U)_{\gamma\beta}(Q_B)_{\beta u,\gamma v}$. The low projectors are real symmetric, so this is $[H_B((V^{-1}U)^\top)]_{uv}$. The latter argument is $U^\top(V^\top)^{-1}$, a Haar-preserving change of the two kernel coordinates. In either case the full spatial coefficient is $t\,v(G)H_B(G)$. The total kernel is $t\,v(G)\chi(G)I$ and the baseline is $v(G)I$.

The symmetric and alternating projectors give $H_{6,\bar3}=(\chi I\pm G^\top)/2$. The singlet and octet in $3\otimes\bar3$ give $G/3,\ \chi I-G/3$. Losing the transpose in the former pair would give incorrect nontrivial modes.

Let $R_j$ range over $\bar F\otimes S$, namely the admissible members of $((p-1,q),(p+1,q-1),(p,q+1))$ for $S=(p,q)$. Put $D_j=d_{R_j}/d_S$, $a_j=C_{R_j}/C_S$ and $a=\sum a_j$. On the Fourier block $S$ the normalized kernels for $\chi$ and $G$ are $aI$ and $\sum_j (a_j/D_j)\overline{\Pi_j}$ respectively, by integrating $v(G)G\otimes\overline{\rho_S(G)}$ and dividing by $\lambda_S$. The latter matrix uses the projectors onto the indicated summands. Consequently the retained singlet coefficient on branch $j$ is $t a_j/(3D_j)$ and the octet complement has coefficient $t(a-a_j/(3D_j))$.

For $G^\top$ there is a first-factor partial transpose. Normalize generators by $\operatorname{Tr}(T^aT^b)=\delta_{ab}/2$ and temporarily conjugate the entire calculation to remove the overline. Put $X=-\sum (T^a)^\top\otimes T_S^a$ and $Y=\sum T^a\otimes T_S^a$. The partial transpose of $X$ is $-Y$. For its square the difference from $Y^2$ is
$$
 \tfrac12\sum_{a,b}[T^b,T^a]\otimes[T_S^a,T_S^b]=\tfrac32 Y.
$$
The positive sign comes from the reversed first commutator and $\sum f_{abc} f_{abd}=3\delta_{cd}$, which follows by applying the double commutator to a traceless fundamental matrix. On a constituent $B\subset F\otimes S$ let $y$ be the eigenvalue of $6Y$ and $x_j$ those of $6X$ on $R_j$. These are $3(C_2(B)-C_2(S))-4$ and $3(C_2(R_j)-C_2(S))-4$ with $3C_2(p,q)=p^2+pq+q^2+3p+3q$. The scalar partial transpose eigenvalues $\pi_j$ are forced by the moments
$$
 \sum\pi_j=1,\qquad\sum x_j\pi_j=-y,\qquad\sum x_j^2\pi_j=y^2+9y.
$$
This determines them also on boundaries, where there are fewer than three distinct $x_j$. The retained sextet coefficients are $t\sum_j(1+\pi_j/D_j)a_j/2$ and the alternating coefficients are their complements in $ta$.

[The independent calculation](check28.py) uses a forward rounded walk and this moment inversion. It checks every Fourier mode through height 399. [The tail proof](geometric.md) covers the rest. For $D_B$ in the $t$-multiplied convention and $C$ its complete sum, each row means $D_B+b C\succeq A P$ on the transverse inputs.

| Branch | $b$ | Safe $A$ |
|---|---:|---:|
| $3\to6$ | 0 | 0.3072814 |
| $\bar3\to8$ | 0 | 0.4846699 |
| $3\to\bar3$ | 0.06 | 0.2308314 |
| $\bar3\to1$ | 0.05 | 0.0867726 |

The total bound is $C\succeq3t^2P$. The first two constants can also be taken as $2\lambda_6,8\lambda_8/3$. The exceptional modes are $S=\bar3,B=1$ and $S=3,R_j=1$ respectively. Inserting those labels in the formulas proves equality there. The Fourier argument first gives positivity on Haar $L^2$. Continuity allows approximation of point masses by normalized neighborhoods, giving positivity on any finite family of points. Multiplication by scalar crossing kernels, contraction against temporal features and integration on the reflected halves are therefore valid.

## 4. The shared-edge comparison

Fix an $x$ edge $e$ and $n$ **distinct** incident spatial plaquettes, $1\le n\le4$. Their outer $x$ crossings are distinct because the transverse displacements are distinct members of $\{\pm\hat y,\pm\hat z\}$ and $L\ge4$. In each right half use $U_i$ pointing from the common crossing to outer crossing $i$. Use $V_i$ in the same direction on the left. These are distinct links. Orient every face through $e$ in the positive direction, and represent the two possible inserted traces by $\rho_i=F$ or $\bar F$. If $e_i$ is the outer crossing directed in $+x$, each multiplier is
$$
 M_i=\operatorname{Tr}\rho_i(e\,U_i e_i^{-1}V_i^{-1}).
$$
Assume the input on $e$ is vacuum. All other $x$ crossings may have arbitrary fixed representations. Test on equal transverse half labels in the cyclic conventions of Section 2, or use a PSD comparison jointly in their $n$-tuples. For $R$ in $\rho_1\otimes\cdots\otimes\rho_n$ let $P_R^{(e)}$ be the link output projection and $Q_R$ the corresponding **full isotypic** projector on the tensor product, of rank $r_R$. Then
$$
 Z^{-1}\operatorname{Re}\operatorname{Tr}\!\left(H P_R^{(e)} \big(\prod_i M_i\big) E K\right)
 \ \succeq\ r_R\,t^n P .
$$
All other outputs are summed, with unchanged exterior. If $t^n$ multiplies the original raw product amplitude the right hand side becomes $r_R t^{2n}P$.

To prove the claim, apply the central projection to $e$ before fixing it. Its temporal vacuum contributes the constant 1. At identity the insertion of $d_R\int \overline{\chi_R(e)}\bigotimes_i\rho_i(e)\,de$ is $Q_R$, including all multiplicities. Gauge fixing and the other complete output sums leave the spatial kernel
$$
 \operatorname{Tr}\!\left(Q_R \bigotimes_i \rho_i(G_i)\right)\prod_i v(G_i),
 \qquad G_i=U_i V_i^{-1}.
$$
There is no partial transpose of $Q_R$ in this formula. A reverse orientation is encoded by the dual representation on the entire corresponding trace. The other fixed crossing factors are ordinary positive scalar kernels. The normalized matrix $\tau=Q_R/r_R$ commutes with simultaneous group action. Its one-factor marginals are $I/3$ by Schur's lemma.

On a Fourier block with labels $S_i$, dividing by the baseline $\prod_i\lambda_{S_i}$ gives, after division by $r_R$, the contraction against $\tau$ of a tensor product of positive matrices
$$
 B_i=\sum_{J\subset \bar\rho_i\otimes S_i}\frac{\lambda_J}{\lambda_{S_i}}\,\overline{\Pi_{iJ}} .
$$
For a unit test vector $\psi$ in the product of the $S_i$ spaces the scalar weights
$$
 \operatorname{Tr}\left((\tau\otimes|\psi\rangle\langle\psi|)\bigotimes_i\overline{\Pi_{iJ_i}}\right)
$$
with the natural permutation of tensor factors are nonnegative and sum to one. Their marginal at $i$ is $d_J/(3d_{S_i})$, since $\operatorname{Tr}_{\rho_i}\overline{\Pi_{iJ}}=(d_J/d_{S_i})I$ by irreducibility. Weighted arithmetic-geometric mean gives the lower bound
$$
 \prod_i\prod_{J\subset\bar\rho_i\otimes S_i}
  (\lambda_J/\lambda_{S_i})^{d_J/(3d_{S_i})}\ \ge t^n .
$$
The last step uses [the directed geometric mean bound](geometric.md) and conjugation. In fact the spatial kernel argument applies to **any** positive matrix in place of $\tau$ with one-factor marginals $I/3$. Back in the projected physical amplitude an arbitrary subprojector need not be a measured link event. The stated comparison uses the full central projector. A nonvacuum input on $e$ adds a temporal feature coupled to $Q_R$ and the vacuum proof does not extend automatically.

## 5. Boundary trace and product on two adjacent faces

For a straight or a bent pair, traverse the two-edge path on the right between the outer crossings via the common crossing. The left path uses reflected transverse links. In the outward orientation of Section 4 the boundary trace after gauge fixing is $\operatorname{Tr}(G_1 G_2^{-1})$. It is independent of the middle edge even before fixing. Thus any fixed input on the middle edge simply gives a positive temporal crossing kernel and that label is unchanged. Now
$$
 \operatorname{Tr}(G_1G_2^{-1})=3\langle\Omega,(G_1\otimes\bar G_2)\Omega\rangle,
 \qquad\Omega=3^{-1/2}\sum_{a=1}^3 e_a\otimes e_a .
$$
The unit vector gives a density matrix with one-edge marginals $I/3$. Section 4 gives the factor $3t^2$ on **every** middle input. The dual orientation follows by conjugation. At vacuum input this is also the singlet part of the two-trace product times three, since $\int\operatorname{Tr}(eG_1)\overline{\operatorname{Tr}(eG_2)}\,de=\operatorname{Tr}(G_1G_2^{-1})/3$. The octet part separately receives $8t^2P$. With the same two signs, the corresponding sextet and conjugate fundamental parts receive $6t^2P$ and $3t^2P$, up to conjugation of labels.

For the unprojected product the complete output sum leaves the two spatial trace factors times two spatial Wilson weights, for any middle input. Each $v(\chi-3t)$ and its conjugate are positive kernels by Section 3. Their product is a positive kernel. Expanding gives the stronger centered inequality in the opening display. Averaging over signs also treats a product of real parts. This is an insertion of the product into one Wilson integral. It uses no probabilistic independence. These results require distinct transverse coordinates for the different faces and give no general bound for a self-intersecting path or an arbitrary longer strip.

## Reproduction

Run `python3 -B check28.py` and `python3 -B tail28.py` with ordinary Python and assertions enabled. Both are standalone. Acceptance decisions are integer or rational. Floats in the transcripts give context only. The largest finite calculation may take several minutes. The scripts verify bounds for the local kernels. The gauge, representation, geometric and reflection deductions are analytic arguments, with independent review still appropriate.
