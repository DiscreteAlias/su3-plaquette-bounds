# Two opposite faces exclude the one-face witness

The [joint feasible point](solution36.md) admits a positive matrix density for the [exact exponential](exp36.md) at every order on one face. Two opposite faces on the same reflection plane already rule it out. A **two-by-two matrix** suffices. This test is outside the relaxation used for the reported bound. Its violation alone gives no increase in the objective after readjustment.

## A necessary square

Use the [site reflection](delete35.md) perpendicular to the axis of the first pair of faces about the central link. Let $V_1,V_2$ be the two faces of a second pair, opposite one another with a common time link. Both are on the fixed plane. Sum out the remaining pair. Write

$$
 z=(4h(V_1)-1)/3,\quad t=(4h(V_2)-1)/3,\qquad F=z+t,\quad G=zt.
$$

Use label 5, the self-conjugate adjoint label, on both axial faces. With $\psi_5$ the conditional expectation of its positive-half label given the fixed planes, define the positive functional

$$
 I(K)=\mathbb E\left[
  \frac{|\psi_5|^2 K(z,t)}{w(h(V_1))\,w(h(V_2))}
 \right].
$$

The fixed-plane factors are positive and the conditional square follows from independence of the reflected halves. Set $A=I(F^2)$, $B=I(FG)$ and $C=I(G^2)$. Then $B^2\le AC$. In particular the following comparison must hold

$$
 I((2F-5G)^2)=4A-20B+25C\ \ge 0.
$$

These products use powers through two in **each** variable. Compute them using the three [single-face coefficient maps](boundary35.md) on the two plane slots simultaneously, with both axial labels fixed to 5. This uses only the existing vertex masses. It never multiplies two separate expectations.

## Exact failure

The [checker](../src/opposite36.py) encloses all three entries by directed rational arithmetic. At the archived point all three are positive. Nevertheless

$$
 2.70536 < B^2/(AC) < 2.70537,\qquad
 -0.0001162771460 < 4A-20B+25C < -0.0001162771459 .
$$

For an independent construction put $e=(1,\chi_3,\overline{\chi_3})^T$. As $z=-1/3+2(\chi_3+\overline{\chi_3})/9$, one has

$$
 81(2F-5G)=e(V_1)^T
 \begin{pmatrix}
 -153&66&66\\
 66&-20&-20\\
 66&-20&-20
 \end{pmatrix} e(V_2).
$$

The [character product implementation](../src/proved.py) squares the coefficients using the opposite-pair layout $(2,2,0)$, contracts the conjugate characters and rounds upward after orbit grouping. Rescale that integer row by $153^2/(10^{18}81^2)$. The other calculation rounds each ordered scalar coefficient upward at scale $10^{22}$ before grouping, then divides by the orbit sizes using the common multiple 96. Both rows have the same 131 nonzero entries and agree within $4\cdot 10^{-18}$ in each rescaled coefficient. Either yields a valid inequality on nonnegative orbit masses.

## A neighborhood excluded even if all other variables change

Let $r$ be the first integer row and $x$ the normalized archived vector of vertex masses. The replay checks

$$
 -r^T x>0.0000529912\,\|r\|_\infty.
$$

Thus a change of at most 0.0000529912 in the sum of absolute changes on the 131 involved coordinates cannot make the row nonnegative, even if every other coordinate changes. If both vertex vectors have total mass one, subtract the midpoint of the largest and smallest coefficient from all 1,523 entries of $r$. The resulting norm is half the coefficient range and the change in the pairing is unaltered. The verified radius in the sum of absolute changes over **all** vertex coordinates then rises to 0.0000784947.

The row generator is available as `opposite36.row(keys)`. A future optimization can impose this comparison or the full matrix of two-face moments while retaining the original one-face constraints.
