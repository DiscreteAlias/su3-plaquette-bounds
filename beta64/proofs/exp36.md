# A limit even with the exact exponential

Consider the previous 170,833 linear comparisons and the four matrix observables $S_0,S_1,S_2,W$ of [one face](boundary35.md). Require a positive matrix measure on $[-1,1]$ with

$$
S_j=\int z^j\,dM(z)\quad (j=0,1,2),\qquad
W=\int f(z)\,dM(z).
$$

For the true Wilson weight take $f(z)=\exp((32/5)(1+3z)/4)/c$. Let $m_f$ denote the infimum of the same objective $t_-+\Delta_-y$ as in the [joint calculation](solution36.md). **Even for this exact exponential**

$$
0.50248342584122 < m_f < 0.50248348788262 .
$$

The same bracket holds for every measurable $f$ satisfying the following inequalities pointwise with the [normalized polynomial and radius](cone36.md)

$$
 \frac{p(z)}{1+\delta}\ \le f(z)\le\ \frac{p(z)}{1-\delta}.
$$

The degree-18 enclosure guarantees this for the true weight. In particular, sharpening the exponential or using higher unmeasured moments cannot close the gap to 0.52776954201452. This statement applies to tests implied by the existence of this one positive matrix measure. It leaves open tests using other observables, such as mixed moments of adjacent faces, or additional structure of the conditional state. There is no physical upper bound here.

## Lower endpoint

Any such measure gives the polynomial program by integration. Equivalently, at every $z$ the ratio $p/f$ belongs to $[1-\delta,1+\delta]$. The [two verified matrix prices](solution36.md#lower-bound-for-every-extension) satisfy

$$
 Y_0+zY_1+z^2Y_2+f(z)C
 = F(z)+f(z)\big(C-(p(z)/f(z))B\big)\succeq0 .
$$

The last term is positive semidefinite by interpolation of the two sign tests. Thus the price works directly for the true weight.

## Upper endpoint with the same vertex masses

Use the [archived point and rational directions](../data/moments36.zip). The even and odd blocks have 60 and 12 rank-one terms at a total of 65 distinct locations. The same function $f$ is used in both blocks. The locations and directions are fixed. The positive coefficients can vary with $f$.

For each block let $A(f)$ be the square matrix with columns given by the upper triangles of $(V_i,z_iV_i,z_i^2V_i,f(z_i)V_i)$, where $V_i=v_iv_i^T$. Let $b$ be the vector of four observed matrices, and $w_0,R$ the archived trial coefficients and approximate inverse. To bound $A(f)$, take $T=10^{48}$ and $a=\lfloor T A(p)\rfloor$ entrywise. Then

$$
 |T A(f)-a|\le D,\qquad
 D_{ij} =
 \begin{cases}
 1+\left\lceil (|a_{ij}|+1)\delta/(1-\delta)\right\rceil
   & \text{on the fourth block of rows},\\
 1 & \text{otherwise}.
 \end{cases}
$$

This follows from $|f-p|\le p\delta/(1-\delta)$, including for negative off-diagonal entries. With $L\le T b\le U$, the [integer checker](../src/cone36.py) bounds

$$
 \eta=\frac{\|\,|T I-Ra|+|R|D\,\|_\infty}{T},\qquad
 e=\frac{\|\,|R(L-a w_0)|+|R|(U-L+D w_0)\,\|_\infty}{T}.
$$

Here absolute values are entrywise. The matrix norm is the maximum row sum. The code clears the denominator of $R$ and $w_0$. For every allowed $f$, these quantities bound $\|I-RA(f)\|_\infty$ and $\|R(b-A(f)w_0)\|_\infty$. The [uniform check](../src/exp36.py) verifies $\eta<1$ and $\min_i(w_0)_i-e/(1-\eta)$ above $9.6\cdot10^{-9}$ and $1.4\cdot10^{-6}$ respectively. It also checks the exponential at each location with separate degree-50 Taylor enclosures.

Consequently $A(f)$ is invertible and the exact solution of $A(f)w=b$ is strictly positive for both blocks. Their direct sum, transformed back to the original basis, yields one positive measure. It supplies every higher moment by integration, with no further change to the linear variables.

At the earlier feasible point the even block by itself also passes the uniform check, with the coefficients above $7\cdot10^{-7}$. Hence the limits on the [individual sector gains](solution36.md#which-sector-matters) carry over to the exact exponential.

## Continuous positive densities also suffice

For the true exponential even atomic support is unnecessary. Replace each point mass by a continuous nonnegative function of integral one supported within distance $\epsilon$ of its location, using one-sided supports at endpoints. Multiply by the same matrix $V_i$. Since $1,z,z^2,f$ are continuous, the new square matrix of integrals converges entrywise to $A(f)$. Add the background density $\epsilon I$ in each block and subtract its four moments from the corresponding right-hand side. The adjusted right-hand side tends to $b$.

By continuity of inversion at an invertible matrix, the adjusted coefficients converge to the strictly positive ones just proved. They remain positive for sufficiently small $\epsilon>0$ in both blocks. Thus one can match all four observables exactly with a continuous positive definite matrix density. The Hankel and localizing forms are then strictly positive at every finite order, since a nonzero vector polynomial cannot vanish throughout the open interval. This does not assert that such a density comes from a Wilson state.
