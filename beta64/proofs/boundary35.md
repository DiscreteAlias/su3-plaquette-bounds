# A small moment program for one face of the reflection plane

There is a way to retain **every axial direction at once** on one plane face. It needs 288 new real numbers. The two largest positive semidefinite matrices have orders 50 and 45. At $b=6.4$ the error in the exponential moment is at most a relative $5.001\cdot10^{-10}$ in the matrix order. The other three measured moments are matched exactly in this assertion.

This is a projection to a single real trace variable and a matrix on seven labels. It forgets other faces, and feasibility does not imply existence of a common lattice state. The earlier linear refit used selected necessary inequalities. The [joint calculation](solution36.md) now bounds the optimum of this whole semidefinite program together with the earlier comparisons.

## Four matrices from the vertex data

Use the conditional independence and labels of the [plane reflection argument](delete35.md). Let $X=h(V)$ on one of the four fixed plane faces and leave the other three untouched. Put $z=(4X-1)/3$. Write $\psi_i$ for the conditional expectation of the axial label $q_i$ on the positive side given both fixed planes. Introduce the positive matrix measure

$$
 M(E)=\mathbb E\left[{\bf1}_{z\in E}\frac{\psi\psi^*}{w(X)}\right],
 \qquad w(X)=e^{bX}/c .
$$

Conjugating every link preserves the law, $X$ and $w$, and conjugates each label. Hence $M$ is real symmetric and commutes with the simultaneous permutation $J=(1\,2)(3\,4)$ of the seven labels numbered from zero.

Let $C_i(a,d)$ be the sum of the ordered vertex masses at $(a,\bar d,i,j,k,l)$ over $j,k,l$. For a real polynomial $f(X)$ of degree at most two, let $f_i$ be its character coefficients in the order used in the [scalar test](delete35.md). The measured data are

$$
 S_r=\int z^r\,dM=\sum_{i<6}\frac{(z^r)_i}{\alpha_i} C_i
 \quad(0\le r\le2),\qquad
 W=\int w(X)\,dM=\sum_{i=0}^6 C_i .
$$

Indeed $\sum_i q_i=1$, and $\sum_{i<6} f_i q_i/\alpha_i=f/w$. The two axial slots give $\psi\psi^*$ by conditioning. The individual $C_i$ need not be symmetric. Only the sums over conjugate pairs and the self-conjugate slots enter these maps. All maps act on the 1,523 existing vertex masses. The formulas here use the exact $\alpha_i$. For rational tests the [checker](../src/boundary35.py) encloses each coefficient with directed intervals.

## A finite lift and a two-sided guarantee

Use the [checked degree-18 polynomial](../../pressure/check_pointwise.py) for $b=32/5$. Write $P(X)=\sum_{r=0}^{18} A_r z^r$. Its uniform relative error against $e^{bX}$ is less than $\varepsilon=1/4000000000$ on $[-1/2,1]$. Let $c_-\le c\le c_+$ be the [single-face bounds](../src/coef19.py), and set

$$
 \ell=(1-\varepsilon)c_-,\qquad u=(1+\varepsilon)c_+,
 \qquad 1<u/\ell<1+5.001\cdot 10^{-10}.
$$

Work separately on the $+1$ and $-1$ eigenspaces of $J$, of dimensions 5 and 2. Use congruences with the sum and difference columns in the checker. Introduce symmetric $S_3,\ldots,S_{18}$ on each space. Impose

$$
 H=[S_{i+j}]_{0\le i,j\le9}\succeq0,\qquad
 D=[S_{i+j}-S_{i+j+2}]_{0\le i,j<9}\succeq0,
 \qquad W\succeq0,\qquad
 \ell W\preceq \sum_{r=0}^{18}A_r S_r\preceq uW .
$$

Thus $H,D$ have sizes $(50,45)$ and $(20,18)$, with $16(15+3)=288$ free entries in total. The other tests have orders 5 and 2. Necessity follows by integrating squares, squares times $1-z^2$, and the scalar polynomial inequalities.

**Converse for the projected moments.** Every feasible solution gives a positive matrix measure on $[-1,1]$ matching all $S_r$ exactly. Its actual exponential moment $W'$ satisfies

$$
 (\ell/u) W\preceq W'\preceq(u/\ell) W .
$$

No inverse of $W$ is required. In particular this conclusion is valid when $W$ is singular.

To prove the measure assertion, take a Gram factorization $S_{i+j}=V_i^*V_j$ of $H$ on the finite space spanned by all columns of the $V_i$. Let $U$ be the span through $V_8$. The shift $T V_i=V_{i+1}$ for $i<9$ is well defined and contractive on $U$, because $D\succeq0$ bounds the squared norm of every shifted combination by its original squared norm. The Hankel identities give $\langle T v,w\rangle=\langle v,T w\rangle$ on $U$.

Write the shift as a column $(A,B)^{\mathsf T}$ in $U\oplus U^\perp$. Then $A=A^*$ and $B^*B\preceq I-A^2$. With $F=\sqrt{I-A^2}$ there is a contraction $R:U\to U^\perp$ satisfying $B=RF$. Define $R(Fv)=Bv$ on the range and put $R=0$ on its orthogonal complement. A self-adjoint contractive extension of the shift is

$$
 C=\operatorname{diag}(I,R)
 \begin{pmatrix} A&F\\ F&-A\end{pmatrix}
 \operatorname{diag}(I,R^*) .
$$

The middle matrix is an involution because $A$ commutes with $F$. Now $C^i V_0=V_i$ for $0\le i\le9$. The spectral measure $V_0^* E_C V_0$ realizes the moments through 18, with at most $\operatorname{rank} H$ atoms on this space. Join the two measures by direct sum and undo the change of basis. Finally $\ell W'\preceq \int P\,dM\preceq uW'$ and the imposed inequalities give the displayed two-sided bound.

## How to turn the lift into linear inequalities

For symmetric matrices $U_0,U_1,U_2$ and positive semidefinite matrices $B_+,B_-$ suppose

$$
 U_0+zU_1+z^2 U_2+(B_+-B_-)P(X)\succeq0
 \quad(-1\le z\le1).
$$

Integrating the trace pairing against the constructed measure gives the linear test

$$
 \sum_{r=0}^2\operatorname{tr}(U_r S_r)
 +\operatorname{tr}((uB_+-\ell B_-)W)\ge0 .
$$

One can verify the polynomial condition by checking positive semidefinite Bernstein coefficients on subintervals. The next example only needs a scalar Bernstein check.

## Two explicit exclusion radii

Use $v=(0,5344,-5344,10000,-10000,0,0)^{\mathsf T}/10000$ and

$$
 Q(X)=\frac{99999999}{10^8}(1+6.4 X+8.963 X^2).
$$

The checker verifies $P-Q>0$ by integer subdivision into 14 intervals. Taking $B_+=vv^{\mathsf T}$, $B_-=0$ and $U_r$ from $-Qvv^{\mathsf T}$ yields

$$
 v^{\mathsf T}\left(u W-\sum_{i<6} (Q_i/\alpha_i) C_i\right)v\ge0 .
$$

All seven slot coefficients lie between zero and $u$. Each orbit coefficient is an average of slot coefficients times $v_a v_d$, hence has absolute value at most $u$. The exact upward evaluation is strictly below $-u/1000$ on the rounded cube trial and below $-u/5000$ on the earlier rational assignment. The test therefore still fails throughout the following closed balls, even if all other coordinates are free.

| Center | Radius in the sum of absolute changes to the 1,523 vertex masses |
|---|---:|
| Rounded numerical trial in [blocktests35.zip](../data/blocktests35.zip) | $1/1000$ |
| Earlier exact assignment at approximately 0.50295197378 | $1/5000$ |

The solver already has a [scalar interpolation row](delete35.md) using this same direction, layout DIII, left endpoint and contact zero. The checker verifies separately that **the actual rounded row used in the refit** excludes both balls, using its largest absolute coefficient. The two tests need not agree on other inputs. Neither exclusion fixes any mass during optimization.
