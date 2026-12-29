# Swapping a coupled pair of occupied paths

At coupling $32/5$, the supplied rational assignment violates 74 rows after collecting equal orbit columns. The counts are 12 bent exchanges, 10 straight exchanges and 52 diagonal tests. The largest ratios of negative to positive contributions are respectively 1.055330906, 1.408905752 and 2.015172731. A counted violation need not be independent of other rows. In particular the maximum straight exchange has equal bills by symmetry and also follows from the diagonal test.

## An explicit cross coordinate

Use the preceding slab and adjacent audits for the same reflection, transfer, coefficient bounds and signed conventions. The spatial orientation is positive $x$ on the common link $e$. Let $C_i$ denote the private three-link path going from its left endpoint to its right endpoint by way of direction $i$. Its holonomy becomes $V_i U_i^{-1}=G_i^{-1}$ in the axial gauge of the slab audit. Choose $\iota:A\longrightarrow S\otimes r$ an isometric Clebsch embedding. For $u,v$ matrix indices of $A$, put
$$
 b_{i,uv}=\sqrt{d_S d_r}\big[\iota^*(D_S(e)\otimes D_r(C_i))\iota\big]_{uv}.
$$
These are orthonormal spatial states on the four links. Indeed the holonomy pullback preserves Haar orthogonality and the two Clebsch contractions preserve the row and column scalar products separately. Extend each by the vacuum on the other private path $j$. Let $R_{dab}$ be the reduced seven-link state obtained by applying spectator occupancy projectors for $d,a,b$ on both sides of the global state and tracing out the remaining links. The masks exclude $i,j$. For $i=j$ only one private path is marked.

Keep the actual exchange
$$
 Z_{ij}(d,a,b)=\operatorname{Re}\sum_{uv}
 \langle b_{j,uv},R_{dab} b_{i,uv}\rangle .
$$
The same expression holds on any reflected or translated copy. Summing spectator projectors gives the corresponding unsplit entry on that seven-link patch by cyclicity on the exterior factors. For $A=1$, use the unit real trace vector $f_s=(\sum_{r\in\{s,\bar s\}}\chi_{\bar r}(e C_i^{-1}))/\sqrt{N_s}$ with distinct letters counted once, $N_s=|\{s,\bar s\}|$. This is the normalized sum of the $b_i$ with $S=\bar r$. Its exchange includes the two mixed signs when $N_s=2$.

## Lower comparison

Write $W_k(d,a,b)$ for ordered wing probabilities, with the central class equal to vacuum ($k=0$), a fundamental or its dual ($k=1$), or the rest ($k=2$). For each fixed opposite mask $d$, the following comparisons are quadratic-form inequalities in the two arm indices $a,b$. In the unnormalized transfer formula, the unchanged input state has common representation $A$ with both private paths vacant. On gauge fixing it contributes $d_A\lambda_A$ times $\operatorname{Tr}(D_A(T_R)D_A(T_L)^*)$ with right and left temporal transport variables. The spatial Wilson weights at both ends are unchanged. In the exchange the equal transfer eigenvalues on bra and ket give the prefactor $d_Sd_r\lambda_S\lambda_r^3$. The endpoint contraction becomes
$$
 \operatorname{Tr}\big(E_i D_A(T_R) E'_j{}^* D_A(T_L)^*\big),\qquad
 E_i=\iota^*(I_S\otimes D_r(G_i^{-1}))\iota,
$$
where the prime refers to the second time slice. This follows by restoring the gauge transport before fixing the two planes, since the coupled matrix transforms as $A$ at its endpoints. Internal vertices cancel along a path. Both endpoint matrices are coupled to $A$ from the start.

Let $Q$ project onto $S\subset \bar r\otimes A$. Its isometric embedding has components $\sqrt{d_S/d_A}\,\overline{\iota_{ap,u}}$ from $a$ into $(p,u)$ by Schur's lemma and the trace. Thus
$$
 (E_i)_{uv}=\frac{d_A}{d_S}\sum_{pp'} D_{\bar r}(G_i)_{p'p} Q_{pu,p'v}
            =\frac{d_A}{d_S} H_S(G_i)_{vu}.
$$
This is the retained kernel in section 3 of the slab audit. With row temporal index $(v,w)$ on the right and column $(u,z)$ on the left, its two spatial factors have indices $(v,u)$ and complex conjugate $(w,z)$ respectively. Hence they form a tensor product of the retained kernel and its conjugate. The corresponding variables are at distinct time slices, including for $i=j$. Multiplication by all other reflected kernels and contraction against the temporal features preserve the comparison, as in the slab audit. The unchanged spectator legs are paired by the same real coefficients on both halves.

When $A$ is fundamental or dual, take $\bar r$ fundamental or dual and choose $S$ the sextet or dual for equal signs, the adjoint otherwise. The lower constant $h$ for $vH_S$ relative to $vI_A$ is respectively $2\lambda_6/t$ or $8\lambda_8/(3t)$. The lower price per input probability is therefore
$$
 \frac{d_S d_r \lambda_S\lambda_r^3}{d_A\lambda_A}
 \left(\frac{d_A}{d_S}h\right)^2
 =\begin{cases}6\lambda_6^3&\text{sextet branch},\\
 8\lambda_8^3&\text{adjoint branch}.\end{cases}
$$
For $A=1$ the real trace at either end supplies $\lambda_s^2 f_s$. The fundamental or higher-character comparison of the adjacent audit gives $v\lambda_s^2 f_s\succeq \sqrt{N_s}d_s\lambda_s^3 v$. Using this at both ends gives $N_s d_s^2\lambda_s^6$ per vacuum input. This step only needs the real sextet comparison.

## Elimination and reproduction

For mode 1 take just the real fundamental exchanges. For mode 2 sum both real higher-character exchanges and the two retained branches for each fundamental input sign. Write $Z$ for the indicated sum. All selected subspaces on a given side are orthogonal by the central or private path letters. The bound from the preceding calculation is $Z\succeq D$ as a real quadratic form, where
$$
 D_1=18t^6 W_0,\qquad
 D_2=(72\lambda_6^6+64\lambda_8^6)W_0+(6\lambda_6^3+8\lambda_8^3)W_1.
$$
For fixed mode $k$, let $U_i(a,b)=W_k(d+i,a+i,b+i)$ with $+$ denoting insertion of a previously absent bit. Cauchy on the shared positive state gives $|Z_{ij}(d,a,b)|\le\sqrt{U_i(a,b)U_j(a,b)}$. In particular, for arbitrary nonnegative arm coefficients $y_a$ and symmetric positive prices $g_{ab}$,
$$
 \sum_{a,b}y_a y_b\bigg[\frac{g_{ab}U_i(a,b)+U_j(a,b)/g_{ab}}2-D_k(d,a,b)\bigg]\ge0.
$$
This eliminates the exchange using a necessary condition. The inequality does not give a completion of a family of seven-link states.

## A stronger centered cross test

For each summand above choose a real $h$ with $h^2$ equal to its downward rounded cost. For example in the real fundamental case $h\le\sqrt{18}\,t^3$. For fixed $d,a,b$ form Hilbert–Schmidt vectors $v_0,v_i,v_j$ by applying the square root of the shared state to $h$ times the input basis or to the two coupled bases respectively, stacking the matrix indices and all summands in direct sums. Use the real scalar product. Then $D=\|v_0\|^2$, $\|v_i\|^2\le U_i$, $\|v_j\|^2\le U_j$. In the occupied mode the common occupied cost can be split proportionately across the two branches. In particular $Z_{ij}=\langle v_i,v_j\rangle$.

For a fixed opposite mask, the matrices across the arms
$$
 E_i=\langle v_0,v_i-v_0\rangle,\quad E_j=\langle v_0,v_j-v_0\rangle,\quad B_{ij}=\langle v_i-v_0,v_j-v_0\rangle
$$
are positive semidefinite as quadratic forms. The single-end kernel in the proof above has transfer scalar $\sqrt{d_S d_r\lambda_S\lambda_r^3/(d_A\lambda_A)}$ multiplying $E_i$ in the Clebsch notation, whereas the input kernel has scalar $h$ times identity. The difference of these kernels is positive by the same single-end bounds. Inserting the difference at only one end or at both ends proves all three comparisons. The identity applies to the diagonal versions $B_{ii},B_{jj}$ too.

The centered comparison is genuinely additional at the level of these local moment conditions. To see this, use four arm indices $0,4,8,12$. Put $D_{aa}=1$, $D_{ab}=1/16$ for $a\ne b$. Let $S$ have all entries one except $S_{04}=S_{40}=-1$, and let $T$ be its image by exchanging $4,8$. Set $E_i=\sqrt D\circ S$, $E_j=\sqrt D\circ T$ (entrywise square root and product), and $B_{ii}=B_{jj}=\mathbf 1\mathbf 1^\top$. Both $E$ matrices are positive by strict diagonal dominance. In each cell the two separate determinants for $v_0$ and the deviations vanish, since $E_i^2=E_j^2=D$ entrywise. Each individual diagonal moment test passes. A shared positive Gram matrix therefore forces $B_{ij}=S\circ T$. Its quadratic form at $(1,1,0,-1)$ is $-3$. This illustrative family concerns local tests only. It is unrelated to the numerical assignment.

One can eliminate the three-vector Gram data directly. Take any three positive semidefinite matrices with entries $\alpha,\beta,\gamma$ across the arms, used to test $E_i,E_j,B_{ij}$ respectively. In each arm cell choose prices $p,q,r$ such that
$$
 \begin{pmatrix}
 2p & \gamma-\alpha & \gamma-\beta\\
 \gamma-\alpha & 2q & -\gamma\\
 \gamma-\beta & -\gamma & 2r
 \end{pmatrix}\succeq0 .
$$
Pair this with the local Gram matrix and sum. The resulting inequality is
$$
 \sum_{a,b}\big[(p-\alpha-\beta+\gamma)D+qU_i+rU_j\big]\ge0.
$$
This form allows signed arm coefficients and keeps the centered cross in the same three-vector test as the two one-end amplitudes.
