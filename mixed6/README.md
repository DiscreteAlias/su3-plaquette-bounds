# Mixed reflection at coupling six

How much must the measured probabilities change to repair a particular six-face table? For the example labelled 15z and a specified family of eight reflection inequalities, the minimum sum $d$ of two total variation distances satisfies

$$
0.0553193022434560 < d < 0.0553193022712921.
$$

The interval has width below $2.8\times10^{-11}$. At least one of the two distributions must move by more than 0.02765965. This limits repairs of this particular example. It gives no additional global lower bound on $u_L(6)$. The [coupling-six plaquette certificate](../certificates/README.md) is a separate calculation.

## Reproduce the result

Run from the root with assertions enabled.

~~~sh
python3 -I -B -S mixed6/check_tv.py
python3 -I -B mixed6/check_haar.py
~~~

The first program uses only the standard library. The second uses NumPy for the array indexing in the independent comparison with the deleted-star rows. Neither requires an optimizer. Both use integer or rational acceptance tests.

## The two projections

At a marked temporal link, order the six incident faces by $x+,x-,y+,y-,z+,z-$. Orient every face outwards along the marked link. The seven labels are the trivial representation, the two fundamental signs, the two sextet signs, the adjoint and a remaining class. In the inherited transfer representation the six-label probabilities are nonnegative and sum to one. The checker enumerates 85,963 retained words in 1,523 orbits. Orbit probabilities are totals. Divide by the orbit size before reading an ordered word.

For a probability vector $x$ on the orbits, $M_1x$ has 49 entries and records the two labels on perpendicular faces. The older square convention conjugates the leg label. The 18 entries of $M_2x$ record one face class (trivial, fundamental pair or other) and the sorted counts of occupied faces on the other two axes. The checker recovers both maps from symmetry votes and from the ordered words, and matches them at $x^0$ against the original square and arm tables.

Here $d$ minimizes
$$
\operatorname{TV}(M_1x,M_1x^0)+\operatorname{TV}(M_2x,M_2x^0)
$$
over these probability vectors satisfying the eight specified directions. TV is half the sum of absolute coordinate differences. There is no optimization over the physical Wilson measure in this statement.

## Why the tests apply

For a normalized one-face weight $w=\exp(\chi_3+\chi_{\bar3})/c$, let $q_j=w_j/w$ be its normalized character component. The $q_j$ need not be pointwise positive. Reflect through the planes $x=0,L/2$. Keeping the plane links fixed pairs each half observable with its reflected conjugate. With $q_i$ on the positive face and $q_{\bar j}$ on the opposite face, choose one of three factors on each of the four plane faces.

| Code | Factor |
|---|---|
| I | $1$ |
| V | $1/\sqrt w$ |
| T | An entry of $(1,\chi_3,\chi_{\bar3})/\sqrt w$ |

The resulting matrix is positive semidefinite under the reflection and transfer assumptions. Products of the numerator characters decompose using $3\otimes3=\bar3\oplus6$ and $3\otimes\bar3=1\oplus8$, together with their conjugates. Every quadratic form in the tests is thus linear in the orbit probabilities with inverse character coefficients. A degree-60 character expansion and a dimension bound give outward enclosures, cross-checked at degree 74. The original assignment passes six unmixed matrices. An explicit negative direction is available for each of the other fifteen arrangements.

## Checking the interval

Let $A$ stack the two projection maps multiplied by 48. Use $s=10^{11}$ and $D=10^{12}$. The outward rows $r_k$ satisfy $r_k x\ge0$ for any feasible $x$. The [prices](data/repair.json) supply $|\gamma_i|\le D$ and $\mu_k\ge0$. For
$$
C_j=s(\gamma^\top A)_j+48\sum_k\mu_k r_{kj},
$$
nonnegativity of the added terms and $\sum_j x_j=1$ give $s\gamma^\top A x\le\max_j C_j$. The TV sum is at least
$$
\frac{s\gamma^\top A x^0-\max_j C_j}{96sD}.
$$
The [30-atom example](data/upper.json) proves the upper estimate using the inward rows. It also passes the fifteen [additional directions](data/directions.json). It fails an unmixed matrix minor, so this upper estimate applies only to the stated directional problem.

The [input prefix](data/point15z-prefix.json) contains the first 6,258 integers of the 251,314-coordinate vector 15z. Its last 1,523 entries are the orbit masses before normalization. These are all the coordinates read by the two checks. The raw objective is unused. The source gzip had SHA-256 `d9cc260b6ee29a9a775d8ee830be7c8dfa08278ac241b3acece33e68f9455724`.

The separate [Haar comparison](check_haar.py) checks 195 supports for the inequality obtained by deleting the six incident weights and integrating out the common Haar link. In the notation of the checker the vacuum, opposite and perpendicular masses are $V,O,A$. The test is $4A^2\le O(\alpha_j^2 V+O+2A)$ with $\alpha_j$ the normalized character coefficient. A nonnegative scalar $t_0$ gives the linear form $4t_0^2\alpha_j^2 V+(1+4t_0^2)O+8t_0(t_0-1)A$. Of the 195 rounded supports at six, 179 would understate the vacuum coefficient if reused at 6.4. The [6.4 calculation](../beta64/README.md) recomputes its coefficients.
