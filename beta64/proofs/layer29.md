# Signed matrices on the seven links

## 1. The actual seven-link variable

Let $a$ be the shared link and $B,C$ the three-link paths from its tail to its head. The direction of $a$ is $x$. The first path steps out in $y$, runs parallel to $a$ and returns. The other steps out along $z$ for a bent pair or $-y$ for a straight pair. The side condition $L\ge4$ keeps the two sets of private links disjoint. Use

$$
 M_B^+=\operatorname{Tr}(U_a U_B^*),\qquad M_B^-=\overline{M_B^+}
$$

and the corresponding operators for $C$. With the slab conventions, the physical state for this placement is

$$
 R=\operatorname{Tr}_{\mathrm{out}}(K^{1/2} H K^{1/2})/\operatorname{Tr}(HK)\succeq0,
 \qquad R_B=\operatorname{Tr}_{C}R,\qquad R_C=\operatorname{Tr}_{B}R .
$$

$K$ is the temporal convolution and $H$ the positive complementary slab. Use a separate joint state for each geometry. The single-square data and measured overlaps come from the same probability vector. The marginals in a given placement can be equated after identifying the paths by the lattice symmetry that exchanges them. Averaging the joint state with its exchange leaves the tests below invariant. Matching every unmeasured matrix element between the two different geometries would be an additional restriction.

**How the optimization enforces the traces.** Eliminate $R_B,R_C$ by substitution before forming the dual. Every tested observable $F$ on $aB$ is represented by $F\otimes I_C$ on $aBC$, including its off-diagonal entries. The corresponding $aC$ observable has identity on $B$. Both operators act on the same copy of $a$ and their sum is priced as a single matrix. It is unnecessary to diagonalize a guessed pair of marginal states. The algebra audit gives an independent partial trace in a multiplicity basis. Its checks include 684 local trace reconstructions, 128 products of matrix units and five complete insertion reconstructions. The optimizer uses the direct seven-link maps for the adjoint lifts. Equality on an untested observable does not by itself supply numerical data about that observable.

### The two reflection directions

Each letter is a representation. The three low letters are $0,+,-$ for the trivial, fundamental and conjugate fundamental. Codes 3, 4 and 5 denote $6,\bar6,8$. In cyclic coordinates the active word is $w=(a,\bar b_3,\bar b_2,\bar b_1)$. The two even positions cross the $x$ bond plane and the two odd positions cross the $y$ plane. Index positions from zero.

* For reflection in $x$ use equal odd letters. The private spectator can be summed, or its full word can be fixed when $c_1=c_3$. In the latter case the spectator crossing is a positive character kernel and the two spectator legs are paired.
* For reflection in $y$ use equal even letters. Sum over the other path. Its mirror is outside the seven links. Conditioning on it as if it were a matched pair would require a separate extension. The transverse argument also prices actual reflected spectator pairs on the larger patch and projects them back onto measured data.
* Exchange the roles of the two paths. For the bent geometry rotate the second transverse direction with the path. Each insertion sign is tested.

For an input projector $P_w$ with the indicated spectator convention, set $T_{fw}=P_f M^\sigma P_w$ and $\Lambda_w=\prod_{i\in w}\lambda_i$. Unchanged spectator eigenvalues cancel. The inherited total and retained crossing comparisons give

$$
 t\,\operatorname{Re}\operatorname{Tr}\!\left(R\sum_f h_f
 \sqrt{\Lambda_w/\Lambda_f}\,T_{fw}\right)
 \ge A\operatorname{Tr}(R P_w).
$$

The total has $h_f=1$ and $A=3t^2$. In the retained tests $h_f=b+\mathbf1_{\{\text{named output at the crossing}\}}$. For a positive insertion in cyclic conventions the tests used were

| Input | Output | $b$ | Lower $A$ |
|---|---|---:|---:|
| $3$ | $6$ | 0 | 0.3072814 |
| $3$ | $\bar3$ | 0.06 | 0.2308314 |
| $\bar3$ | $8$ | 0 | 0.4846699 |
| $\bar3$ | $1$ | 0.05 | 0.0867726 |

Conjugate both labels for the opposite insertion. The retained kernel proof and spectral review are dependencies. The optimization used these scalar tests in both directions. It leaves open further vector tests coupling unequal transverse inputs.

## 2. A simultaneous signed matrix inequality

Write $D$ for a real diagonal price on a four-letter word. Let $G$ price the joint observation of the central class and the two private occupancy triples, measured in the wing table. The central classes are vacuum, either fundamental and everything higher. The signs of the two fundamentals remain distinct inside the maps. Symmetry identifies the two copies of $D$. Write $\mathcal D=D_B\otimes I_C+D_C\otimes I_B+G$, with factors ordered by their link names. For each comparison $r$ in Section 1 write $U_r=\sum_f h_f\sqrt{\Lambda_w/\Lambda_f} T_{fw}$. Search for $\alpha_r\ge0$ with

$$
 \mathcal D+\sum_r\alpha_r\left(2A_r P_{w_r}-t(U_r+U_r^*)\right)\succeq0 . \tag{1}
$$

Tracing (1) against $R$ proves $\operatorname{Tr}(R\mathcal D)\ge0$. The measured inequality counts each ordered four-letter mass twice, summed over the four exterior counts. It counts one joint marginal of the ordered wings. Each ordered wing event has its orbit mass divided by the number of distinct orbit members. The two prices of a shared observation are collected before normalization. This construction is a dual search in the joint-state problem. A column of probabilities passing a list of these inequalities need not have any positive matrix completion.

### Mapping all input and output sectors

Use all $3^7$ words on the low alphabet. At the endpoints and four internal vertices decompose into irreducible representations and keep their multiplicities. Each insertion is a gauge intertwiner. Its matrix is the identity on the representation factor and a real signed map on multiplicities. Fixing the conjugation convention at the second endpoint is essential. There are 27,336 sectors with 78,947 low multiplicity coordinates. The largest low sector has order 18. The independent enumeration found 67,500 directed word branches and 1,239,976 nonzero sector maps.

The algebra audit reproduces signed cycles $-1/81$, $-7/288$ and $+1/27$. In the first example the two channels into a common low output contribute $+1/9$ to the inner product of the columns. Their shared octet contributes $-1/9$. The columns are orthogonal with unit norms. Taking absolute values before summing would change their Gram matrix. The second negative cycle involves two-dimensional source multiplicities. Both kinds of interference survive in (1).

The sharp order 17 from the audit is for a compressed block consisting of a particular high image and its low parents. That reduction can discard coordinates visible to a marginal. The full test used all one-step output coordinates. The largest uncompressed block used here has order 884. The low-to-low part includes both directions of a transition when both are priced. All high-to-high entries in this pencil are diagonal.

The joint symmetry reduction uses global conjugation, path exchange and simultaneous endpoint reversal with conjugation. In the stored sector order $(u,v,b,c,d,e)$ the last operation sends the sector to $(v,u,\bar c,\bar b,\bar e,\bar d)$. The reversal switches the endpoint triples and reverses each internal pair. The dual convention at the second endpoint cancels the endpoint conjugation. The generators permute inputs and outputs and act by isometries on the multiplicity spaces. Prices are tied under these permutations, so positivity is constant on each orbit. The code checks that the 3,630 orbits cover every joint sector. It separately checks 324 single-square sectors at each of seven remaining spectator occupancy patterns. The full test therefore checks 5,898 matrices with 307,502 diagonal coordinates and 3,124,274 signed off-diagonal contributions before collection.

### Why an unmeasured spectator cannot evade the test

Let $X$ be the chosen set of private input paths, closed under reversal and conjugation and containing the vacuum. For the wide search $X$ is all 27 low paths. The earlier searches use smaller sets. Let $O$ include $X$ and every private path reached by one insertion on $X$. Outside $O$ set $D=0$. Set $D\ge0$ on $O\setminus X$. Price the joint central class above the two fundamentals nonnegatively. Also require $G\ge0$ whenever both private occupancy triples are nonzero.

The numerical decomposition introduces a real transfer price $Z(a,B,k)$ for $B\in X$ and nonzero spectator occupancy $k$. Impose $G(a,\mathrm{occ}(B),k)\ge Z(a,B,k)$. For each fixed $k$, test the whole unconditional one-face comparison operator with diagonal $D(a,B)+Z(a,B,k)$ on $X$ and $D(a,B)$ elsewhere. It is independent of all remaining spectator coordinates and tensors with their identity. Deduct this positive operator on the subspace with spectator outside $X$. Repeat in the other placement. The residual diagonal is then

| Private paths | Remaining diagonal |
|---|---|
| Both in $X$ | $D(a,B)+D(a,C)+G$ |
| Only $B$ in $X$ | $D(a,C)+G-Z(a,B,\mathrm{occ}(C))$ |
| Only $C$ in $X$ | The exchanged expression |
| Neither in $X$ | $G$ |

All remaining off-diagonal terms originate with both paths in $X$. Include both copies of every insertion and every reachable output in the joint matrices. Away from them the last three rows are nonnegative by construction. The first row for inactive higher central letters through code 5 is tested separately. Beyond code 5 both $D$ and all transitions vanish and $G$ is nonnegative. The same diagonal check applies to the residual one-face operators. Thus this is an outer relaxation of the physical problem including arbitrary high spectators. No trace mass is dropped at the edge of the finite alphabet.

### Exact acceptance test

The check uses integer prices and signed enclosures of every off-diagonal coefficient with denominator $10^{16}$. The bare map stores the sign and exact rational square. Combining it with outward bounds on $t$ and the spectral ratios requires only integer square roots. Replace an interval $[l,r]$ by $l$ and debit $r-l$ from both incident diagonals, after applying the nonnegative multiplier. The inequality $2|xy|\le x^2+y^2$ justifies the debit. Eliminate each high diagonal $d>0$ by a Schur complement, flooring each quotient and debiting one unit on the row diagonal for every nonzero remainder. Zero high diagonals require zero couplings. Check the remaining matrix by fraction-free elimination with explicit zero-pivot tests. The exact check never uses the trial eigenvalue tolerance.
