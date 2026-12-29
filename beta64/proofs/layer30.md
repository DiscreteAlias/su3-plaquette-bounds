# Conditional states and the continuous comparisons

## What the conditional state must do

Let $e$ be a spatial link in the $x$ direction and choose one of the four squares at $e$, in direction $+y$ for definiteness. Write $c$ for the parallel opposite link. The other three paths of length three at $e$ are on the near side of the transverse bond plane. Their reflections at $c$ are on the far side. The four square links and eighteen spectator links are distinct, including at $L=4$. The geometry and one-cell proof give the ordering.

Write $R$ for the normalized physical slab density. Use the projectors $\Pi_u$ and $\widehat\Pi_v$ onto the near and reflected spectator events. Each event records occupancy of all nine links on its side, with $512$ choices. For square $i$ the actual unknown is

$$
 \rho^i_{uv}=\operatorname{Tr}_{\mathrm{outside}\ i}
  (\Pi_u\widehat\Pi_v R\widehat\Pi_v\Pi_u)\succeq0 .
$$

The row sum is the corresponding near conditional matrix. The column sum is the far one. For instance, summing also over all near masks with a specified event $q$ on just the private path of square $j$ gives

$$
 \sum_{u:\,u_j=q}\sum_v \rho^i_{uv}
 =\operatorname{Tr}_{j\setminus i}(\Pi_q R_{ij}\Pi_q),
$$

where $R_{ij}$ is the seven-link marginal of the same $R$. The other face has the corresponding equation with $i,j$ exchanged. Orthogonality of the projectors and cyclicity on the traced factors prove these identities for **every matrix element**. Rotating or reflecting the patch gives the other placements. The role of one global $R$ is to require agreement on overlaps. The proof uses its necessary consequences. It does not assume a theorem extending arbitrary pair marginals to that state.

### A common three-coordinate compression

The signed low-sector matrices of the seven-link calculation link each square to its reflected spectator path. The shared three-coordinate compression used the vacuum, and the two unit complex trace vectors. The link prices were free on the vacuum weight, the combined image weight and the real transition from the vacuum to the sum of the two traces. Inside the signed model the image weight is paid by the two complete monochromatic word sectors. Those sectors dominate the two ray populations. On the reflected side this can be implemented by adding the excess to the two image diagonals, preserving positivity. The real transition was taken from the signed matrix elements.

The second calculation kept all three neighboring paths on each side and all four choices of active face. Define the unit vacuum $o$, the real trace $f=(\chi_3+\chi_{\bar3})/\sqrt2$, $h^2=18t_0^6$ with a positive rational $t_0\le t$, and temporarily use unscaled populations

$$
 P_{uv}=h^2\langle o,\rho^i_{uv}o\rangle,\qquad
 A_{uv}=h\,\operatorname{Re}\langle f,\rho^i_{uv}o\rangle,\qquad
 Y_{uv}=\langle f,\rho^i_{uv}f\rangle .
$$

Thus $P,Y\ge0$ entrywise and $A^2\le PY$ entrywise. Put $E=A-P$ and $D=Y-2A+P$. For the transverse reflection the three arrays $P,E,D$ are positive semidefinite on the near versus far labels. For the axial reflection fix the two opposite-edge masks on the parallel links. Use both right arm masks as a row label and both left masks as a column label. The same three forms are positive semidefinite there. In particular there is only **one** $A$ in the two tests.

Here is the slab argument for the double insertion. Stripping the active vacuum leaves the bare kernel at each end. Replacing a vacuum by $f$ restores a factor $t^2$ and inserts the real trace. After subtracting $h$ times the vacuum the crossing factor is $v(t^2 f-h)$, with $v$ the normalized Wilson weight. Its character coefficients are nonnegative by the directed fundamental comparison and $h\le3\sqrt2\,t^3$. For $D$ use this kernel at both ends. For $E$ use it at one end and the ordinary positive kernel at the other, and average the two placements with the factor $h$. The two active crossings are vacuum on the transverse plane. On the axial plane the conditioned parallel spectator factors are positive crossing kernels. All remaining labels are half-functions and their reflected partners. The same bond gauge fixing as in the prior slab proof works on the two periodic planes. No sign on individual unmatched entries of $E$ or $D$ follows from this argument.

The ordered wing table $W_f(d,a,b)$ records the central link class and three four-bit masks, one each for the opposite links and the right and left arms. Clearing bit $i$ from all masks is denoted by $T-i$ for $T=(d,a,b)$. The row population $P_{i,u}$ is $h^2W_0(T-i)$. A trace image belongs to the target event $W_1(T)$ with central link in a fundamental or its dual. All participating faces must use this one population.

For a target, the product norm of the trace projections on two different paths is at most $1/18$. The trace ray has 18 equal Schmidt coefficients across the common link versus the private path. Contracting the common factors gives the norm bound. The scalar comparison matrix on $n$ chosen paths is $G=(17I+\mathbf1\mathbf1^\top)/18$. With prices $h_j\ge0$, positivity of $\lambda G^{-1}-\operatorname{diag}(h_j)$ implies $\sum_j h_jY_j\le\lambda W_1(T)$. Indeed the Gram matrix of the weighted inclusions is bounded in norm by the scalar matrix with entries $\sqrt{h_i}G_{ij}\sqrt{h_j}$. The two formulations have the same largest eigenvalue test after congruence. This is how the two adjacent faces and both other choices at the common link are charged together.

### Eliminating the conditional entries

The files **common30.py** and **flow30.py** divide $P,A,Y$ by $h^2$. They collect labels and sum matrix entries in the corresponding bins, preserving positivity by congruence. The first keeps axial and transverse tests in the same solve. The second admits arbitrary functions of all nine near occupancy bits and the identical function on the reflected side. This permits grouping by observed shortages. The group assignment can be chosen from a trial point because validity holds for every partition.

For a pair of bins let $\bar a,\bar h$ be the averages of the two row and column prices on vacuum and image. Use $c$ for a free price on a measured vacuum cell of the exterior table and $b\ge0$ for an upper price on its two monochromatic image words. Let $C,F,B$ be the applicable entries of the positive matrix prices on $P,E,D$, added over the two directions. After subtracting the priced forms, the remaining test is

$$
 \begin{pmatrix}
 \bar a+c-C+F-B & B-F/2\\
 B-F/2 & \bar h+b-B
 \end{pmatrix}\succeq0 .
$$

Its trace against the shared two-dimensional state is nonnegative. This eliminates the hidden entries. The code also checks the preceding weighted population matrices. In the adaptive version $c=C=0$ and $b$ is common. There can be an extra constant nonnegative price on $E$ with a credit from the one-end exchange bound in the conditional review. The signs and the half factors in the display depend on using the same off-diagonal variable in all these terms. Signed prices are reoriented before the integer pivot tests.

## A continuous comparison on all four wings

The following calculation grows out of the one-cell test. It also works with the real sextet trace and the adjoint trace. The key step is to keep the sign of the off-diagonal response when summing the transverse positive form.

Use the unscaled $P,A,Y$ of the preceding section. A single subscript denotes a sum over the reflected event and $*$ denotes the sum over both. Fix arbitrary $\xi_u\ge0$. Positivity of $E$ on the vector $\mathbf1+\xi$ and symmetry give

$$
 E_*\ge -2\sum_u \xi_u E_u-\sum_{u,v}\xi_u^2(E_{uv})_+ .
$$

Indeed negative entries in the quadratic term can be dropped when bounding it above. Positive ones use $2\xi_u\xi_v\le \xi_u^2+\xi_v^2$. Now $Y_*-P_*=D_*+2E_*$. On a cell with $P>0$ put $z=\sqrt{Y/P}$. The common determinant gives $E/P\le z-1$ and $D/P\ge(z-1)^2$. The contribution after the preceding comparison, divided by $P$, is at least

$$
 (z-1)^2-4\xi(z-1)-2\xi^2(z-1)_+ .
$$

For $\xi\ge0$ define

$$
 b(\xi)=2\xi+\xi^2/2,\qquad
 a(\xi)=1+4\xi-\frac{(1+2\xi)^2}{1+b(\xi)}.
$$

Adding $bz^2$ to the last scalar expression gives a lower bound $a$. To verify it, complete the square on the two pieces. The two minima on unrestricted real $z$ are $1+4\xi-(1+2\xi)^2/(1+b)$ and $1+4\xi+2\xi^2-(1+\xi)^4/(1+b)$. They agree identically. If $P=0$, then $A=0$ and the claimed inequality follows from $Y\ge0$. This proves

$$
 Y_*-P_* \ \ge\ \sum_u \big(a(\xi_u)P_u-b(\xi_u)Y_u\big).
$$

The positive-part bound has been taken before aggregating. There is no assumption that the unmatched cells themselves have positive response.

### Measured form

Use either the fundamental family with $N=18$, or the combined sextet and adjoint family with $N=64$. In the first case let $m_{\rm all}$ be the sum of the two monochromatic probabilities and $H$ a lower rounding of $18t^6$. In the second take the three monochromatic words in $6,\bar6,8$ and the corresponding downward-rounded sum $72\lambda_6^6+64\lambda_8^6$. The higher-character proof explains the Fourier comparisons, sign convention and Schmidt ranks. In particular the two higher families are orthogonal on the central link and have product-norm bounds $1/72$ and $1/64$ for different active paths. Their sum obeys the weaker common bound $1/64$. Use the appropriate central class $f=1$ or $2$.

For an ordered target $T=(d,a,b)$ choose any subset $J$ of the bits common to the three masks. Set

$$
 p_{TJ}=H\sum_{i\in J}W_0(T-i),\qquad
 c_{TJ}=\frac{N-1+|J|}{N}W_f(T).
$$

Apply the same nonnegative price to the selected faces at this target, independently across targets. The preceding comparison and the common population bound prove

$$
 \boxed{\displaystyle
 4(m_{\rm all}-Hp)\ \ge\
 \sum_T\max_{J}\sup_{\xi\ge0}
 \big\{a(\xi)p_{TJ}-b(\xi)c_{TJ}\big\}.}
$$

The empty subset has value zero. For any fixed $\xi$ and subset size, it suffices to take the largest source masses because $a\ge0$ and the price of the target depends only on subset size. This also holds when some masses vanish. With positive source and vanishing target the supremum is infinite.

For a nonzero target the entire price continuum is tractable. The derivative $da/db$ is

$$
 \frac{4(\xi+1)(\xi^3+7\xi^2+7\xi+2)}
 {(\xi+2)(\xi^2+4\xi+2)^2}.
$$

It starts at one and decreases to zero. Its derivative has numerator $-4\xi^2(\xi^4+12\xi^3+36\xi^2+36\xi+12)$ and denominator $(\xi+2)^2(\xi^2+4\xi+2)^3$. If $c\ge p_{TJ}$ choose zero. Otherwise bracket the unique solution of $p_{TJ}\,da/db=c$ with rational endpoints. The value at the lower endpoint is a lower bound. Concavity in $b$ gives an upper bound by extending its tangent to the upper endpoint's $b$. The verification uses outward rounding of the final sums on a $10^{-24}$ grid. Trial numerical slopes play no role in this check.
