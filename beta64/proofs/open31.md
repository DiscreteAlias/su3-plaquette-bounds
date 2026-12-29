# Higher representations and the single-path test

This continues the [double-vacuum argument](live31.md). Take the sextet, conjugate sextet or adjoint, with $\lambda_r$ in place of $t$. The same proof applies because the constant block of $v\overline{D_r}$ is $\lambda_r I$ for each irreducible $r$. The normalized open-path basis has $d_r^2$ states for each sign. The factor $\lambda_r^2$ from the ratio of the transfer weights and the two constant Fourier blocks together give $\lambda_r^4$. This step does not require an unprojected higher-character insertion estimate.

## The case when both paths coincide

Use the same path at the two distinct ends of the time slab. Transport then becomes the orthogonal projector onto its effective open-path representation, with the central edge vacant. That projection lies inside the word sector where all three private labels have the opposite cyclic sign to the original central label. Both constant spatial blocks concern this same face, one at each time. Its two temporal arms are initially vacant.

At fixed parallel spectators let $P$ group the right and left arms into vacuum and occupied, with initial central label $r$ and opposite parallel label zero. Write $Y$ for the measured output probability with central vacuum and private labels $\bar r$ in cyclic convention. The reflection and exchange of the space and time coordinates leave the parallel labels unchanged after simultaneous conjugation. The same statement holds with a one-sided vacancy count. By the two by two argument in the preceding note, for $u,b>0$,
$$
 Y\ \ge\ \frac{\lambda_r^4}{(1+1/b)u^2}
 \left[P_{00}-(1+b)\left((1-u)^2P_{00}+2(1-u)P_{01}+P_{11}\right)\right].
$$
The proof uses $\lambda_r^4$ against a nonnegative intermediate projection before lowering the coefficient. The verification takes the sum of the two ordered mixed entries. It keeps the terms in the indicated order before combining orbit columns. In particular $1-u$ may be negative. For an exact signed mark in a histogram use the fundamental. The two vacancy-count tables resolve the higher labels as well.

A numerical eigenvector or nonlinear solver is unnecessary for finding these supports. At each $u$ minimize the scalar quadratic upper price by choosing $1+b$ near $\sqrt{P_{00}/(w^\top P w)}$. Integer rounding and rational replay determine which supports actually separate. Searches on H and the later example selected 291 and 250 rows, respectively. They are searches at different data. They need not be linearly independent.

## The higher exchange between distinct private paths

Keep the fundamental exchange variables and the two higher families from the direct model. For the higher families, sum the exact comparisons across $6,\bar6,8$ with the lower coefficient $h\le\min(\lambda_6^4,\lambda_8^4)$. Use $P$ from the full higher central class in the ordered masks, including the unobserved higher tail. The larger class has a larger matrix in positive semidefinite order because the omitted labels separately have positive arm matrices. This justifies the replacement in $w^\top P w$. For the positive $P_{00}$ term we must **subtract** the tail. The two private paths are both vacant in this event. Dropping the second path constraint while retaining the count of the other vacant parallel neighbors gives the upper bound
$$
 T=\operatorname{sq}(6,0,0,0,3-|d|).
$$
The index 6 in this table denotes the unresolved tail after the two sextets and the adjoint. The mask $d$ excludes both active bits. The resulting necessary inequality is
$$
 Z_{ij,6}+Z_{ij,8}\ \ge\
 \frac{h}{(1+1/b)u^2}\big[P_{00}-T-(1+b)w^\top P w\big].
$$
Here the sextet term includes both signs. The stored codes for these families are 3 and 5. The computation adds 66 supports. These rows really contain the same unknowns as the earlier partial-trace comparisons.
