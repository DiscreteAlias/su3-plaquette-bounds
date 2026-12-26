# Simultaneous projected trials at a fixed exterior

## Verdict

The proposed inequality is valid. Two distinct exact input pairs with both legs vacant produce orthogonal projected trial vectors, including when they feed **the same exact output pair**. This permits charging one physical output bin once across all these inputs. Equal probabilities from symmetry can still represent disjoint physical events. Their price contributions must be added when compressing the equation into orbit columns.

The earlier single-source channel tests inspected below do not use this orthogonality. They give valid separate comparisons. A local example shows why those comparisons alone do not suffice to obtain the new inequality. I make no claim of logical independence from the entire earlier relaxation.

## Definitions

Use the transfer operators and orientation in section 3 of the analytic review. In particular $B=H_0^{1/2} K^{1/2}/\sqrt Z$ and $N$ multiplies by the conjugate trace of the cyclic spatial square. The adjoint $N^*$ produces positive output legs. An input $s=(i,j)$ specifies exact irreducible labels on the two ordered parallel marks. The projector $E_s$ also requires two vacant legs and a common fixed event on the exterior parallel links. The event can be an exterior histogram pair. Use a finite set of **distinct** input pairs.

For each fine output $f=(I,J)$ with $I\subset3\otimes i$ and $J\subset3\otimes j$, let $F_f$ project onto that ordered output, two positive legs, and the unchanged exterior condition. Put

$$
\begin{aligned}
p_s&=\|B E_s\|_{\rm HS}^2,\\
W_{sf}&= w_{iI}w_{jJ},\qquad
w_{iI}=\frac{d_I\lambda_i}{3d_i\lambda_I},\\
Y_{sf}&=\sqrt{\frac{\lambda_i\lambda_j}{t^2\lambda_I\lambda_J}}\,
B E_s N F_f .
\end{aligned}
$$

Set $W_{sf}=0$ and $Y_{sf}=0$ for unreachable outputs. The single-source identities proved in the analytic review give

$$
\|Y_{sf}\|_{\rm HS}^2=p_sW_{sf}/t^2,
\qquad
\sum_f\operatorname{Re}\langle B,Y_{sf}\rangle_{\rm HS}
\ge 3t(p_s+G_s).
\tag{1}
$$

Here $G_s$ is the nonnegative true cap gain. The second inequality concerns the **sum** over $f$. It imposes no individual lower bound on a projected pairing. In the argument below the same amplitude $h_s$ must multiply every output of that input.

## Orthogonality at the shared output

For $f\ne f'$ orthogonality in Hilbert–Schmidt space follows by cycling the mutually orthogonal right projections around the trace. For $f=f'$ the identity required is

$$
E_s N F_f N^* E_{s'}=0\qquad(s\ne s').
\tag{2}
$$

Two direct proofs give (2).

**Color contraction.** The initially empty legs are projected onto the fundamental after $N^*$. Integrating each empty leg between the two copies of the cyclic trace gives a factor $1/3$ and ties its two matrix indices independently. The surviving operator is $1/9$ times the product of the following two operators, with the unchanged exterior projection and the two leg vacancies understood,

$$
C_{i,i';I}=\sum_{u,v} P_i M_{\overline{U_{uv}}} P_I M_{U_{uv}}P_{i'},
\qquad C_{j,j';J}.
$$

The sum intertwines both left and right translations by unitarity of the fundamental matrix. The one-link blocks of $L^2(\mathrm{SU}(3))$ are mutually inequivalent irreducibles for the product of the left and right groups. Therefore $C_{i,i';I}=0$ if $i\ne i'$. If $i=i'$, the scalar is $d_I/d_i$ on $P_i$, as computed in the analytic review. The other mark gives the same conclusion. This also recovers the norm in (1).

**Local gauge representations.** Act by four independent group elements at the square corners on just the four cyclic square edges, leaving every exterior edge untouched. Multiplication by a closed trace and all link representation projections commute with this unitary action. With both legs empty, the input transforms on the square as the four corner representations $(i,\bar i,j,\bar j)$, or all their duals depending on the pullback convention. Distinct ordered inputs have inequivalent corner tuples. The maps $F_f N^* E_s$ therefore have orthogonal ranges. This proof needs no symmetry of the environment under a change of only the square edges. It uses the square action before multiplication by $B$.

Finally the cross inner product at a shared $f$ is proportional to

$$
\operatorname{Tr}(F_f N^* E_s B^* B E_{s'}N F_f)
=\operatorname{Tr}(B^* B E_{s'}N F_f N^* E_s)=0 .
$$

Thus (2) applies even if $B^*B$ mixes the input labels. Mere orthogonality of the $E_s$ by itself would not justify dropping the cross terms.

## A price per physical target

Partition the fine outputs into ordered physical bins $Q$, with projectors denoted by the same letter. These can include unused fine outputs. Set $P_Q=\|BQ\|_{\rm HS}^2$ and $W_{sQ}=\sum_{f\subset Q}W_{sf}$. For $h_s\ge0$ and $c_Q>0$, expand

$$
0\le\sum_Q c_Q
\left\|B Q-\frac{t}{c_Q}
\sum_{s,f\subset Q}h_s Y_{sf}\right\|_{\rm HS}^2 .
$$

The mixed pairings satisfy $\langle BQ,Y_{sf}\rangle=\langle B,Y_{sf}\rangle$ for $f\subset Q$. The $Y$ cross terms vanish by (2). Substitution of (1) proves

$$
\boxed{\displaystyle
\sum_Q c_Q P_Q\ \ge\
6t^2\sum_s h_s(p_s+G_s)
-\sum_s h_s^2p_s\sum_Q\frac{W_{sQ}}{c_Q}.}
\tag{3}
$$

A zero price is allowed if no positive-amplitude input reaches that bin. One can omit such bins. Repeating an input with the same sign and exterior would require squaring the **sum** of its amplitudes. Two projections of the same physical law, such as a histogram table and a vacancy-count table, are not disjoint exteriors.

The cost is attached to the output **event**, independent of whether it shares a stored probability column with a different event. For example, when the exterior is symmetric, $(H,+)$ and $(+,H)$ can have equal stored probabilities while still being disjoint ordered mark outputs. Two prices on those cells contribute their sum times the common column. Conversely, the two fine outputs $(6,8)$ and $(8,6)$ fall into the very same ordered coarse event $(H,H)$ and its price occurs once. These rules apply to input sums as well. Equal prices on symmetry-related events are optional.

At six, reducing $6t^2$ to $1.071198$ is safe against the true $p_s+G_s\ge0$. Only then substitute a lower bound for $G_s$ that can have either sign. Upper estimates on the $W_{sf}$ enlarge the subtracted cost. In a row with lower bound zero, round each net coefficient towards positive infinity on nonnegative columns. The new source builder's $R=0$ support is the continuous endpoint of the general formula when $\min g_i>0$.

## Which targets overlap

The following counts are per fixed exterior, for positive output legs, before symmetry reduction. Each entry reports the number of output pairs with that many incoming ordered input pairs. The opposite sign gives the same counts.

| Table and output resolution | One | Two | Three | Four | Six | Nine |
|---|---:|---:|---:|---:|---:|---:|
| J, fine | 25 | 0 | 0 | 0 | 0 | 0 |
| J, stored | 9 | 6 | 0 | 1 | 0 | 0 |
| Seven labels, fine | 36 | 36 | 0 | 9 | 0 | 0 |
| Seven labels, stored | 9 | 18 | 6 | 9 | 6 | 1 |

For J the three possible inputs on one mark have disjoint fine images $0\mapsto3$, $3\mapsto\bar3,6$ and $\bar3\mapsto0,8$. The higher bin merges $6$ and $8$. Consequently exact disjointness already suffices for J. In the seven-label table the same exact $3$ can come from $0$ or $8$, and the same exact $8$ can come from $\bar3$ or $6$. This is where (2) adds information beyond disjointness of the fine labels.

## Relation to the earlier inequalities

I traced the channel generators in the archived sources. The adjacent model's channels.py and the signed archive's cuts.py use one source per weighted comparison. The later channels6.py and upgrade.py add a gain to a specified input. The paired variant averages the two sign comparisons. It correctly allows two equal stored columns to reappear with their arithmetic-mean coefficients. The fixed-input filters likewise retain distinct signs on the remaining links when merging higher targets. I found no erroneous multi-input summation in these paths. The older directed tests in the adjacent model's model.py already combine sets of inputs in a different way, with a vacant mark and a bound on compatible target supports. They do not directly implement (3) for arbitrary marked pairs with prices on each output.

Here is a local separation from the continuous family of individual positive-direction comparisons. Take the four ordered inputs in $\{\bar3,6\}^2$ and the common **exact** output $f_0=(8,8)$. Use homogeneous test data

$$
p_s=W_{sf_0},\qquad G_s=0,\qquad P_{f_0}=9t^4,
\qquad P_f=0\quad(f\ne f_0).
$$

Each inequality $3t^2p_s\le\sum_f\sqrt{p_s W_{sf}P_f}$ is an equality. In (3) give $f_0$ price one, send the other prices to infinity, and choose $h_s=3t^2/W_{sf_0}$. The right side tends to $4\cdot9t^4$, so sufficiently large finite prices already violate (3). Both marks are occupied in every source. These are local algebraic data only. They do not demonstrate failure of a complete earlier feasible point.

## Equivalent tests and refinements

**Real weights.** Put $A_s=3t^2(p_s+G_s)$ and $D_s(c)=\sum_Q W_{sQ}/c_Q$. At fixed prices the best amplitude on a positive-mass input is $h_s=A_s/(p_s D_s(c))$. A zero-mass input has $G_s=0$ and can be omitted. If using a signed lower support for $G_s$, replace the numerator by its positive part. At fixed amplitudes the infimum over prices is equivalent to

$$
\sum_s h_s A_s\le
\sum_Q\sqrt{P_Q\sum_s h_s^2 p_s W_{sQ}} .
\tag{4}
$$

The optimal price is $\sqrt{\sum_s h_s^2 p_s W_{sQ}/P_Q}$ when both parts are positive. Boundary values are limits. A finite candidate row needs only the rational parameters in (3), independently of how they were found.

**Allocation form.** The family (4) for all nonnegative amplitudes is equivalent to the existence of $a_{sQ}\ge0$ satisfying

$$
\sum_s a_{sQ}\le P_Q,\qquad
A_s\le\sum_Q\sqrt{p_s W_{sQ}a_{sQ}} .
$$

Indeed the nonnegative attainable demand vectors form a compact convex downward-closed set by concavity of the square root. Its support at $h\ge0$ is the right side of (4), by maximizing over the budget of each bin separately. Downward closure lets one replace a separating normal by its positive part for a nonnegative demand. This proves sufficiency as well as necessity. The allocation variables represent a mathematical budget. They need no physical interpretation as finer label probabilities.

**Both signs.** Within marked-input trials the two signs have disjoint output legs. They can share a single calculation with independently priced signed targets. For each input one may combine a common amplitude $b_s=\min(h_s^+,h_s^-)$ from both signs using the stronger paired cap gain $G_s^{\rm pair}$. Replace the summed source contribution inside $6t^2$ by

$$
2b_s(p_s+G_s^{\rm pair})+
\sum_{\sigma\in\{+,-\}}(h_s^\sigma-b_s)(p_s+G_s^\sigma).
$$

The squared costs still use the full amplitudes $(h_s^\sigma)^2$, once per sign. The negative-output gain is read in the conjugated convention for marks and exterior labels.

**Equal-leg trials.** With both marks vacant, one can instead start from equal occupied legs $d,d$ and use the earlier reflected lower pairing $3t p_d$. Distinct $d$ produce distinct corner tuples $(\bar d,d,\bar d,d)$, so (3) also combines those trials, with the weights applied to the two legs. They may be combined with marked trials if every shared fine output has distinct corner tuples. For the same positive insertion on both families, a common fine output must have all four labels positive. After removing the duplicated all-vacant input, the sole possible coincidence among the first six labels is marked input $(8,8)$ versus equal-leg input $d=8$. Drop one of that pair or account for a cross term. For opposite insertion signs further coincidences occur. With positive marked insertion and negative leg insertion they are $(3,3)$ versus $d=\bar3$ and $(\bar6,\bar6)$ versus $d=6$. The other case is conjugate. The orthogonality proof does not justify treating such coincidences as disjoint.

## Reproduction

Run the following command in this directory.

~~~sh
python3 -B simultaneous_check.py
~~~

It enumerates the fusion images, the ordered overlaps and the possible corner coincidences for the two trial families. The transcript is in simultaneous_check.txt. The proof of Hilbert–Schmidt orthogonality and the price inequality is analytic.
