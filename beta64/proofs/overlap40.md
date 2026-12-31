# One law on the three overlapping reflection planes

All four [earlier matrix measures](ceiling39.md) give conflicting answers on a shared pair of faces. The strongest **lattice assignment** nevertheless survives. A different law matches its vertex data and extends to a strictly positive smooth density on the 19 local links. Two lattice refits then lower the feasible endpoint.

For the local problem defined below, the [earlier lower certificate](trace39.md#repricing-after-a-joint-lattice-fit) and the new witnesses give

$$
 0.50249267916273 < m_{\mathbb C}\ \le\ m_{\rm overlap}
 < 0.50591444607795.
$$

In particular the increase in the minimum is in $[0,0.00342176691522)$. Whether it is positive remains open. Even an optimum in this relaxation leaves more than **86.46%** of the gap from the lower certificate to 0.52776954201452. These ceilings apply to the relaxations only.

## The local condition on links

Mark a time link $U$. The six incident plaquettes each use a separate three-link return path $S_i$ from the end of $U$ to its start. Use outgoing orientations, so $V_i=U S_i$ and $\chi_i=\operatorname{Tr}V_i$. Write $A,B,C$ for the three pairs of opposite paths. The plane normal to $A$ contains $U,B,C$. The plane normal to $B$ contains $U,A,C$. Their common part on this patch consists of seven links, namely $U$ and both triples in $C$.

Retain all 46,052 variables, 10,570 signed equations, the normalization and 171,312 inequalities. In addition require **one probability law on the 19 links** with the following properties.

1. Its expectations of all ordered products of the six outgoing $q$ labels are the prescribed vertex masses. Use the [seven labels](delete35.md#the-conditional-square), with $w_i=\exp((32/5)\operatorname{Re}\chi_i/3)/c$.
2. Conditional on the 13 local plane links $U,B,C$, the two axial triples of $A$ have a distribution of the form $\int k\otimes k\,d\lambda(k)$, identifying the second triple with its reflected copy. Require this for all three choices of axis under the same law. The kernels and mixing distribution may depend on the retained plane links.

Use the permutation and conjugation symmetries of the isotropic problem. Averaging a law and its symmetry images preserves the condition, since one can include the symmetry choice in the mixing variable. All conditional distributions here are regular conditional probabilities, with equalities understood almost everywhere.

For the physical law the [fixed-plane factorization](delete35.md#the-conditional-square) gives independent copies given the two **entire** fixed planes. Forgetting the unobserved plane links gives exactly the mixture in item 2. Taking conditional expectations from a single joint law enforces the tower identity for every bounded function of the shared links. In particular, the law of $A$ given $U,C$ obtained by averaging over $B$ agrees with the disintegration of the $U,A,C$ marginal. Conditioning on different sets of observed links need not produce equal kernels.

This is a necessary local projection. Extending the law to the whole lattice, or matching additional nonvertex variables to joint link observables, is a further requirement. The other lattice variables enter through the retained comparisons.

## A conflict at one shared event

Let $r_i$ denote the real seven-vector of single-face labels in the [even and odd coordinates](trace39.md#the-continuous-program), before taking conditional expectations. Then $e_0^T r_i=1/w_i$ and $\ell^T r_i=1$ for $\ell=(1,1,1,1,1,0,0)^T$. Write $w_A=w_{A+}w_{A-}$ and similarly for the other pairs.

The matrix measure $N_A$ on $B,C$ is the marginal weighted by $r_{A+}r_{A-}^T/(w_Bw_C)$. Item 2 makes it positive semidefinite. All 5,868 previous entries follow from item 1, including the odd cross terms. For any event $E$ in the traces of $C$ the two planes must give the same value

$$
 \int {\bf1}_E\,w_B\, (N_A)_{00}(dB,dC)
 =\mathbb E\!\left[\frac{{\bf1}_E}{w_Aw_C}\right]
 =\int {\bf1}_E\,\ell^T N_B(dA,dC)\ell .
$$

Here $dA,dB,dC$ in the integrals denote trace variables. More generally replacing $e_0e_0^T$ on the left by a real symmetric matrix $H$ inserts $w_A r_{A-}^T H r_{A+}$ on the right. These identities hold as measures on the common pair. Testing only against the old products of the seven single-slot functions would miss the following conflict.

Take $E$ to mean that both traces equal $-1/5$ with zero imaginary part. This is site 1 twice in zero-based indexing. In the [old repair](projection39.md#exact-repair-of-the-moment-equations) the correction uses only $J^4$, with $1\notin J$ and site 1 fixed by conjugation. Thus the event is unchanged even after averaging the correction. For each saved representative use the same law in each orientation after relabeling axes.

| Representative | Left side, rounded | Right side, rounded | Strict lower bound on difference |
|---|---:|---:|---:|
| First | 0.052056286 | 0.049629571 | 0.002426715207 |
| Second | 0.052056263 | 0.049629551 | 0.002426712375 |
| One-tenth mixture | 0.051945935 | 0.049543158 | 0.002402776903 |
| Further refit | 0.052315937 | 0.049762340 | 0.002553596899 |

The [checker](../src/overlap40.py) expands ordered atoms and uses directed intervals for both exponential weights. This separates the specific representatives. The event is a weighted test, so the discrepancies are not probability distances.

## A joint construction

Use the same 13 [actual trace sites](projection39.md) in every slot. Let $X$ be the distribution with all six weights removed, so the probability masses are $X\prod_i w_i$. We store one **ordered** value for each symmetry class. The 91 unordered site pairs form triples, up to exchange of pairs and simultaneous conjugation. There are 65,890 independent values for the $13^6=4,826,809$ ordered sites.

For every fixed $B,C$, take the $13\times13$ slice $X_{ijBC}$. Require a factorization $D D^T$ with $D$ entrywise nonnegative. This is complete positivity in the real matrix sense. Multiplying by the six weights rescales the rows of $D$ and multiplies by a positive constant. Normalizing each nonzero column to a probability vector and using its squared column sum as its mixing weight gives the conditional mixture of identical draws. There are 2,206 orbits of fixed tuples. The tensor symmetries check all three directions at once.

To lift to links, choose an SU(3) matrix of each trace and randomize by Haar conjugation. Given $U$, take two independent Haar links of each triple and determine the third from its prescribed holonomy. Use a common Haar $U$ and independent randomizations given the six sites. The same site-to-triple kernel applies on both reflected sides. It preserves each mixture of identical draws, including when conditioning on the full four fixed triples. In particular all seven common links are literally the same random variables for the two planes.

### Exact matching

Write $h=(1,z,z^2,w,t^2,t,zt)$ with $z=(4\operatorname{Re}\chi-3)/9$ and $t=\operatorname{Im}\chi$. The [checker](../src/law40.py) removes the second-slot conjugation used by the earlier axial convention and divides the 1,523 vertex masses by their orbit sizes. On all six slots use the invertible [character expansion](trace39.md#matching-rule-and-symmetry) of $h/w$ in the outgoing labels. Each odd row contributes a factor $-i$. The odd total parity entries vanish, and the even entries include the sign $(-1)^{k/2}$ for $k$ odd slots. This gives the target tensor of $h$ products for $X$, including normalization from the six $w$ factors.

In both target and site calculations the pair transform sums both orders for distinct input indices and uses the diagonal once. Three applications to the symmetric pair tensor evaluate every ordered six-slot product. Thus the comparison also fixes all the earlier four-slot matrix moments.

The character and site centers have error at most one at scale $K=10^{40}$. The individual character coefficients have magnitude below 3. The character product error in scaled units is bounded by $6(3K)^5$, since the ordered label masses sum to one. At site $i$ use the largest absolute scaled function center plus one as envelope $u_i\ge K$. The site product error is at most $6\prod u_i/K$. The checker sums these bounds against absolute masses and adds the largest center discrepancy. Both directed residuals are below $1.6\cdot10^{-37}$.

On the seven interpolation sites $J$ the true inverse has maximum row sum below 4 by the [previous inverse check](projection39.md#exact-repair-of-the-moment-equations). Apply it in all six slots to the residual. Each mass changes by less than $7\cdot10^{-34}$. Average over the symmetries to preserve them. The checker uses a common upward-rounded guard on **every** entry. All ordered masses remain strictly positive.

### Exact conditional factorization

For each slice let $A$ be the actual matrix after correction. A numerical square root, rotations and inversion propose a rational matrix $T$. All acceptance tests use integers. With $S=A T^T$ and $M=T A T^T$, certify $e\ge\|M-I\|_\infty$ with $e<1$ in maximum absolute row sum. The entrywise guard $g$ on $A$ changes column $j$ of $S$ by at most $g\|T_{j,:}\|_1$ per entry. It changes $M_{ij}$ by at most $g\|T_{i,:}\|_1\|T_{j,:}\|_1$.

Using these enclosures, every row satisfies

$$
 (1-e)\min_j S_{ij} > e\sum_j |S_{ij}|.
$$

The symmetric matrix $M$ is positive definite, so $T$ is invertible. The binomial series gives $\|M^{-1/2}-I\|_\infty\le e/(1-e)$. Hence $S M^{-1/2}$ is strictly positive entrywise and its Gram matrix is $A$. This argument covers every admissible correction at once. It certifies more than separate semidefinite and entrywise tests.

### Smooth densities also work

Replace the atom at site $i$ by the strictly positive density $g_{i,n}(V)$ proportional to $\exp(-n|\operatorname{Tr}V-\chi_i|^2)$ relative to Haar. The trace converges in law to the site, including at the boundary, since every neighborhood has positive Haar measure. Use the conjugate densities on conjugate sites. Each of the seven function integrals converges to its old evaluation. For large $n$ the new evaluation matrix on $J$ remains invertible. Apply the same six-slot correction to the resulting small residual. Its size tends to zero. Each strictly positive invertible Gram factor persists for sufficiently small perturbations by the preceding open inequalities. There are only finitely many slices.

Relative to product Haar on the 19 links, take the density

$$
 \left(\prod_i w_i\right)\sum_{a_1,\ldots,a_6}
 X^{(n)}_{a_1\ldots a_6}\prod_i g_{a_i,n}(U S_i).
$$

For fixed $U$, product Haar makes the six holonomies independent Haar before tilting. Thus exact normalization and all moments follow from the corrected table. Given the fixed triples, the axial density is a positive sum of the completely positive slices with the same kernel on the two axial sides. This proves the link condition for every fixed configuration. It also shows why requiring smoothness or full support alone cannot remove these assignments.

## Refits and remaining gap

| Vertex data | Lattice adjustment | Strict feasible score ceiling |
|---|---|---:|
| [Earlier refit](../data/refit39.zip) with the [new common law](../data/common40.zip) | None | 0.50624328543094 |
| Same [common law](../data/common40.zip) | 161 changed coordinates | 0.50592835740307 |
| [New common law and vertex data](../data/join40.zip) | 161 changes after mixing | 0.50591444607795 |

The first refit keeps the vertex data fixed. For the second start with $249/250$ of the normalized earlier refit and $1/250$ of the [real four-face assignment](../data/point38.zip). Refit the entire joint distribution against the changed vertex data. Each archive contains ordered orbit values at scale $10^{51}$, numerical rotation hints for difficult slices and the sparse rational changes to the lattice coordinates. The checker reconstructs all coordinates, repeats every equality and inequality, and computes the score from the corrected charge. The gain of 0.00032883935299 in the displayed feasible endpoint narrows the possible range of the minimum. It gives no new lower price.

The [numerical refit](../fit40.py) starts with the first common law. It changes basis on each slot to separate the seven measured functions from six free directions. In symmetric pair coordinates it projects three whitened matrix views and a scalar copy onto one symmetric tensor with its measured block prescribed. Cone projections use positive semidefinite slices and a positive scalar margin. A separate rotation search and the exact tests above establish complete positivity. On the lattice side we eliminated the signed equations as in the [previous restoration](../finish39.py), reserved the vertex data and minimized charge with a small penalty on absolute changes, adding failed rows. This searches for feasible points. The numerical search restricts the vertex direction and gives no optimality guarantee.

## A further shared-link test

There is an additional requirement from resampling $U$. Divide the physical measure by the six incident weights and renormalize. Every remaining Wilson factor is independent of $U$, so conditional on all other links, $U$ is now Haar. Each $U S_i$ is therefore Haar. In particular

$$
 \frac{\int |\chi_i|^4\,dX}{\int dX}=2.
$$

Indeed $|\chi|^2=1+\chi_8$ and the adjoint character is real, orthogonal to the constant and of squared Haar norm one.

The checker sums out the other five slots with the same correction guard. The first law gives a ratio strictly between 3.002544345 and 3.002544346. The second gives a ratio strictly between 3.002556946 and 3.002556947. The smooth lifts approach these values too. This excludes the constructed laws from the resampling condition. Whether other laws at the same lattice scores satisfy it is open.

One possible next calculation would enforce the conditional Haar identity with the **same** $U$ for all six holonomies. Averaging each trace against a separate independent Haar draw would discard correlations through the common link.
