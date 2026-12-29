# Six-face and color constraints at β = 6.4

The [cube tests](cube34.md) and [six-face extension](cubeall34.md) use the same 144 binary orbit masses. No cube coordinate is fixed in the optimization. Changing the state on one face must respect a shared bound on the populations of all six real trace rays. These are necessary conditions on a common twelve-link state. They do not parameterize its full density operator.

The [generator](../src/layer34.py) starts with the 160,801-row program. The archived assignment at about 0.50295197378 satisfied the original 131,138 inequalities. It was already excluded before the present extension. Here are exact integer sign counts on that same assignment.

| Additional tests | Rows | Negative on the assignment |
|---|---:|---:|
| Conditional cube reflection and insertion | 242 | 72 |
| Two singlet contractions | 440 | 19 |
| Three-slot Casimir | 413 | 350 |
| Existing reflection matrices in new directions | 3,405 | 2,037 |
| All six faces together | 99 | 33 |
| Site reflection with plane factors | 52 | 15 |
| Opposite pair reflection | 1 | 0 |
| Total | 4,652 | 2,526 |

The counts refer to indexed rows. Some directions agree after projection. The 341 cube rows are pairwise distinct. The independent [geometry check](../src/crosscheck34.py) generates all 48 actions from the vertices and tests the comparison matrix using a diagonal matrix plus a rank-one update. For a nonzero triple of totals $s_i$, the required integer cap $u$ must satisfy $18u>17s_i$ and $\sum_i s_i/(18u-17s_i)\le 1$. Indeed $18(uI-B)$ is $\operatorname{diag}(18u-17s_i)-vv^T$ with $v_i=\sqrt{s_i}$. The check tests both $u$ and $u-1$.

## Pair channels come from one positive state

Use the [label and flux conventions](layer19.md) on the six outgoing half-links at a vertex. Fix a resolved tuple of labels with mass $p$. Restricting the positive slab state by the label projector preserves positivity. Gauge projection restricts the endpoint factors to the SU(3) invariant tensor space. Tracing out the other degrees of freedom gives a positive operator of trace $p$ there. A cube symmetry or charge conjugation changing the tuple representative transports the state and each operator together. One may average over the stabilizer. For partially unresolved tuples the same reasoning applies before summing over refinements.

The pair insertion on slots $i,j$ is $-6\sum_a T_i^a T_j^a$. Its expectation is stored in the form $F_{ij}=lp+(h-l)z$ for the allowed eigenvalue interval $[l,h]$. The [color code](../src/color34.py) reconstructs precisely these entries, using the split indices in [corners.py](../src/corners.py).

Take two fundamental and two conjugate slots, with both other labels trivial. Up to permuting slots the two invariant contractions are
$$
 A=\delta_{13}\delta_{24}/3,\qquad B=\delta_{14}\delta_{23}/3.
$$
They have norm one and overlap $1/3$. They span the singlets since $3\otimes\bar3=1\oplus8$, each summand occurring once. A fundamental-conjugate pair has eigenvalues $8,-1$ on those channels. Thus the two split entries $x,y$ for one fundamental with the two conjugate partners are exactly the expectations of $P_A,P_B$. For integer prices $a,b$ the operator $aP_A+bP_B$ has trace $a+b$ and determinant $8ab/9$. It follows that
$$
 6(ax+by)\le [3(a+b)+\sqrt{9(a-b)^2+4ab}]p.
$$
Round the square root upward on a grid of spacing $10^{-6}$ and take coprime nonzero prices of absolute value at most nine where the two coordinates differ. In particular $9x+5y\le10p$ is exact.

### Why a violation alone is insufficient

On columns $(p,x,y)=(4792,9040,9042)$ the archived assignment gives $(9x+5y)/p\simeq10.17285245$. Set $d=x-y$. Replace $x,y$ by their average, add $d$ to each of columns 9236 and 9241, and subtract $d$ from each of 9238 and 9239. The replay doubles all numerators and the common denominator to keep integers. It checks every original equality and inequality, the variable bounds and the unchanged objective. All four two-contraction geometries now obey
$$
 72(x+y-p)^2+9(x-y)^2\le8p^2.
$$
This ellipse follows by writing a real two-dimensional density matrix in the orthonormal basis $A,(3B-A)/\sqrt8$. Its first diagonal entry is $x$ and its off-diagonal entry is $(9y-8p+7x)/(4\sqrt2)$. Nonnegative determinant gives the displayed test. This repair applies to the original program and this local family only. In contrast, the [three-profile exclusion](cube34.md#exclusion-after-eliminating-every-cube-mass) survives arbitrary changes of the entire cube table with the wing and shared marginals held fixed.

## Three slots

For a set $I$ of three resolved nontrivial slots, the operator for $\sum_{i<j\in I}F_{ij}$ has eigenvalues
$$
3\left(\sum_{i\in I}C_i-C_J\right),\qquad J\subset\bigotimes_{i\in I}V_i.
$$
This is the square of the sum of the generators expanded in the three factors. When the other three labels are resolved, the dual of $J$ must occur there. Otherwise the generator keeps every outcome on $I$. Minimum and maximum bound the sum after multiplication by the tuple mass. Different triples can overlap. No simultaneous diagonalization of overlapping operators is used.

The remaining rows use the [2,570 reflection matrices](layer21.md), the existing site-reflection tests with plane factors and the [opposite pair matrix](layer19.md). Floating-point eigenvectors only choose directions. The archive contains integer profiles, and the verifier generates the rows by the existing directed formulas. No accuracy claim for a floating-point primal vector is used.
