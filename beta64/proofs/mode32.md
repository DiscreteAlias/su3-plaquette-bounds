# A nonconstant lower comparison on the one-path reductions

Assume the isotropic Wilson, slab, reflection and orientation conventions of the earlier open-path and resolved space-time audits at $\beta=32/5$. On a selected path let the central input be $r$ and its opposite link and the two temporal arms be vacant. At the two ends use that same open path. The reduced output is a projection inside the word $(0,\bar r,\bar r,\bar r)$ with the central link listed first. Denote the measured mass of that word at the specified parallel exterior by $Y$. The exterior can be either a pair of ordered three-bit masks, a pair of signed histograms, a pair of vacancy counts or a one-sided count. All of these commute with the insertion. The second mask is at the translated opposite link.

Write $A_{ab;sl}$ for the resolved tensor on this path, summing all other arms. One may refine the opposite crossings first and then sum the desired event. The exterior parallel labels stay fixed under interchange of the time and spatial axes followed by conjugation. The identities are
$$
 A_{ab;sl}=A_{sl;ab},\qquad [A_{ab;sl}]_{ab}\succeq0,\qquad
 P_{ab}=\sum_{s,l}A_{ab;sl}.
$$
The alphabet consists of $0,+,-,H$ at the mask or histogram sites, and $0,+,-,6,\bar6,8,H$ at the count sites. Use the identical grouping in each index. In particular
$$
 B=[A_{00;sl}]_{sl}\succeq0,\quad B\preceq P,\quad B_{sl}\ge0,\quad
 \mathbf1^\top B\mathbf1=P_{00}.
$$
The matrix inequality follows by swapping the index pairs and using the other positive slices. The entrywise sign follows from a diagonal temporal entry at fixed spatial labels. No sign of an unmatched arm entry of $A$ is needed.

## Retaining the other spatial Fourier blocks

The two end kernels in the open-path projection argument are $v(G)D_{\bar r}(G)$ and its conjugate in reflected matrix indices. The transfer ratio is $\lambda_r^2$. The transpose of $D_r(G^{-1})$ has already been taken in writing the first kernel, as in the previous coupled-path audit. In a Fourier block $S$ of the first kernel the matrix integral is
$$
 \int v(G)D_{\bar r}(G)\otimes\overline{D_S(G)}\,dG
 =\sum_{J\subset\bar r\otimes\bar S}\lambda_J\Pi_J.
$$
Indeed the central weight acts by its normalized character coefficient on each irreducible summand, including multiple copies. The second kernel has the corresponding conjugate orientation. The original scalar spatial kernel in the same block has eigenvalue $\lambda_S$. For $S=0$ use $d_0=1$. At a retained nonzero label choose
$$
 0\le d_S\le \frac{\min_{p+q\le |r|+|S|}\lambda_{(p,q)}}
 {\lambda_r\lambda_S},
 \qquad |(p,q)|=p+q.
$$
All highest weights appearing in the product have height at most the sum of heights. Subtracting either simple root lowers this height by one. This bound works for either choice of orientation and either sign. On the unresolved remainder use zero. Thus the end kernel dominates the scalar one with block multipliers $\lambda_r d_S$, tensored with the identity. The comparison is in positive kernel order. Both replaced kernels are positive, on separate end indices. Tensoring the comparisons, multiplying by the other crossing kernels and contracting with the reflected features gives
$$
 Y\ge \lambda_r^4 d^\top B d.
$$
This argument uses the same projections, transfer ratio and two central labels as the previous constant-block comparison. It gives additional necessary conditions on measured marginals of a common tensor, regardless of how the private-path exchange entries move.

For $u,b>0$ and $w=\mathbf1-u d$, the weighted square estimate and $B\preceq P$ give the explicit row
$$
 Y\ \ge\ \frac{h}{(1+1/b)u^2}
 \left[P_{00}-(1+b)w^\top P w\right],\qquad 0<h\le\lambda_r^4 .
$$
First lower the coefficient against the nonnegative quadratic form $d^\top B d$. The linear expression can have either sign. In mode32.py the parameters use the inherited rational coefficient enclosures. Any subset of nonconstant blocks may be dropped by a mask. The final row coefficients round upwards on nonnegative variables. All stored supports have negative integer pairing with the incoming rational point.

## A short example

At site 64 use ordered masks $(1,1,0)$ and $(0,0,0)$, fundamental $r=+$ and the four-label alphabet. Take $d=(1,3/4,3/4,0)$, $u=21/20$ and $b=20$. The exact comparison demands more than $0.00009234529821$ while the point supplies less than $0.00008943455944$. The input matrix $P$ is positive definite. For this one site the simple tensor $P_{ab}P_{sl}/\sum_{i,j}P_{ij}$ satisfies all slice and exchange requirements above and the constant-block-only output test. This demonstrates the extra force of the retained spatial labels on this reduction. It makes no assertion of a joint completion at different sites. The calculation appears in quickmode.py.
