# Branch-sensitive charge

## A branch-sensitive inequality

The useful additional information comes from retaining a part of the spatial crossing kernel through projection. Write $r_{iA}=d_A/(3d_i)$, adding the fractions within a bin, and $L_{iA,j}=r_{iA}\mathbf1_{i=j}$. On the leg axis and exterior axis respectively, we obtain
$$
 \begin{split}
 D+\frac{\theta}{\kappa_x} L(C-\theta P)L^\top
 &\succeq \theta LPL^\top,\\
 \sum_A D_{iA,jB}+\frac{\theta r_{jB}}{\kappa_{jB}}(C_{ij}-\theta P_{ij})
 &\succeq \theta r_{jB}P_{ij}.
 \end{split}
$$
The other marginal retains $A$. Equality in the summed comparison forces each retained marginal to carry exactly its dimension fraction. This prevents moving all of the demand to an inexpensive output near saturation.

Here are the constants obtained by kernel comparison. The sharp intervals in the accompanying review concern the stated coefficient comparisons. The subsequent finite programs use smaller rational parameters.

| Comparison | Admissible $\kappa$ | Limiting nontrivial Dynkin label |
|---|---:|---|
| Full input-output matrix along the leg axis | 3.00442 | $(0,8)$ |
| Retaining $3\to\bar3$ or $\bar3\to8$ across the exterior | 2.30681 | $(1,0)$ |
| Retaining $3\to6$ or $\bar3\to1$ across the exterior | 0.65591 | $(0,1)$ |
| Uniform exterior estimate including higher branches | 0.65591 | $(0,1)$ |

### Kernel proof

On the insertion square only, replace $v$ by $v^\sharp=\sum_S d_S u_S\chi_S$, leaving $Z$ unchanged, and call the resulting real comparison table $P^\sharp$. Put $N(S)=\{R\subset\bar3\otimes S\}$ and $u_S=\min(\lambda_S,\omega_S/t)$. The coefficient test is
$$
 t\left(\frac{[\chi_S](\chi_3 v)}{[\chi_S]v}-3t\right)
 \ge\kappa\left(1-\frac{u_S}{\lambda_S}\right).
$$
It proves $C-\theta P\succeq\kappa(P-P^\sharp)$ on the appropriate axis. The kernel comparison also gives $D\succeq\theta LP^\sharp L^\top$ or $\sum_A D_{iA,jB}\succeq\theta r_{jB}P^\sharp_{ij}$. Eliminate $P^\sharp$ separately in each comparison. The auxiliary table may depend on the branch.

For the uniform comparison take $\omega_S=\min_{R\in N(S)}\lambda_R$. A pointwise isometry linear in $\bar U$ maps each source space into the indicated neighboring representations. Project onto source eigenvalues $tu_S\ge s$, apply the isometry, dominate by the output spectral projection at $s$, and integrate $ds$. This proves the needed operator order. The partial trace of the isotypic projector on $3\otimes j$ equals $(d_B/d_j)I_j$, giving precisely the retained fraction. The derivation with indices is in `review25axis/projected.md`.

For the leg axis, multiplication by $\mathrm{vec}(\bar U)/\sqrt3$ permits a stronger bound. Restrict to finite source spaces and invert convolution only on the finite union of neighboring representations. Compression of that inverse has eigenvalue
$$
 \zeta_S=\sum_{R\in N(S)}\frac{d_R}{3d_S\lambda_R}.
$$
Indeed the two isometry vectors contract to $\chi_3(UV^{-1})/3$. Moving the square roots across the finite operator norm inequality gives $tu_S\zeta_S\le1$, so take $\omega_S=1/\zeta_S$. Exhausting the finite spaces gives the continuous kernel order. This argument uses no everywhere-defined inverse on the full space.

For the exterior marginal the actual half features give a direct compression. In the notation of `review25geometry/harmonic.md` use the insertion of the unnormalized invariant vector $E$ between $j$ and $S$. The PSD operators $F_R=(d_j/d_B)E^*(\Pi_B\otimes\Pi_R)E$ sum to identity. Take $\omega_S=\lambda_{\min}(\sum_R\lambda_R F_R)$. The full calculation there includes both retained sides, the Casimir sign under partial transpose and the two enhanced low channels. The earlier uniform isometry bound stays valid for all branches. Direct compression is justified on the actual half features.

Two independent finite computations checked the inverse formula with different cutoffs. The degree-208 calculation checks 6,785 nontrivial labels through height 115. At greater height, pair each term with $k\le8$ fundamental factors and $l$ conjugate factors with the term $(k+10,l-5)$. The inclusion $\bar3\subset3\otimes3$ ensures nondecreasing multiplicity. With $x=16/15$, the weight ratio is at least
$$
 x^5\frac{(116-k)!\,k!}{(111-k)!\,(k+10)!}.
$$
The paired average of the fundamental count is at least nine. All other terms have $k\ge9$. The coefficient ratio is the mean of $k/x$, which finishes the tail. The second check uses degree 172, height 92 and a different pairing and also checks the enhanced exterior constants.

### A test using only three probabilities

For $i=0,j=+$ and $g=h$ set $p=P_{0+}$, $m=m_{+,-}$ and $n=m_{+,6}$ in $Y$, or use $m_{+,H}$ for $n$ in $R,J$. Retain $B=-$. The dimension fraction is $1/3$. The marginal estimate and the individual capacities imply
$$
 (\theta+\kappa)\sqrt p
 \le (1+3\kappa/\theta)\sqrt{m/(3t)}+\sqrt{2n/(3\lambda_6)}.
$$
With $\kappa=2.30681$, the coefficient gap
$$
 (\theta+\kappa)^2-\frac{(1+3\kappa/\theta)^2}{57t}-\frac1{3\lambda_6}
$$
exceeds 0.16. Cauchy–Schwarz gives $\boxed{p\le19m+2n}$. The same integer inequality holds as a quadratic form on any nonnegative exterior vector. This follows by multiplying entrywise upper envelopes by the nonnegative products of coordinates and using Cauchy–Schwarz again. No scalar inequality at unequal leg exteriors follows from that argument. In the mark geometry these terms are scalar at every exterior pair by the perpendicular reflection.
