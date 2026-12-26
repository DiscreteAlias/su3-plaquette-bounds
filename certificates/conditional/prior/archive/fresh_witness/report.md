# What the 0.401982896953 point certifies

The point passes the finite system in the Adjacent note. Two additional necessary tests rule out extending these same coordinates to the Wilson law. Both use only coordinates already present. Neither argument excludes all other assignments at this value of $y$.

## A rotation of two occupied parallel edges

Use the plane of transverse coordinates $(y,z)$. Write $X_{a,b}$ for occupancy of the positive $x$ link at transverse site $(a,b)$. After summing out the two central bits and the number of occupied legs, the position-resolved shared law gives the joint distribution of

$$
u=(X_{0,1},X_{-1,0},X_{0,-1}), \qquad
v=(X_{1,1},X_{2,0},X_{1,-1}).
$$

The lattice symmetry $(y,z)\mapsto(-z,y)$ sends the pair $(-1,0),(1,-1)$ to $(0,-1),(1,1)$. Thus $E[u_2v_3]=E[u_3v_1]$ with indices starting at one. Both pairs use distinct edges on every torus of side at least four. For the two archived points the comparisons are as follows.

| Point | First probability | Second probability | Second minus first |
|---|---:|---:|---:|
| Strong | 0.131764349519 | 0.148388150654 | 0.016623801135 |
| Near the minimum | 0.124104100470 | 0.095645449930 | −0.028458650541 |

For the stronger point the exact difference is $18556801266717747/1116279069767441717$. This test needs only rotational invariance of the law, without any transfer or reflection bound. It is the two-edge projection of the six-edge overlap of this neighborhood with its quarter turn.

## A signed spectator test on the legs

Fix $e=-$, $c=+$, $k=2$ and use the three remaining histogram possibilities $g_H=(2,0,0,1)$, $g_-=(2,0,1,0)$, $g_+=(2,1,0,0)$. Put $A_j=N(-,+,00,g_j)$ and $B_j=N(-,+,++,g_j)$. Let $C_j$ be the finer mass for the ordered legs $(0,+)$. The mark-bisecting reflection makes the $2\times2$ matrix with diagonal $A_j,B_j$ and cross entry $C_j$ positive semidefinite. Indeed, the mark and all four opposites are fixed crossing labels or sums of such labels. The reflection proof uses nonnegative Fourier multipliers for these crossing kernels. Sum over the positions consistent with each histogram. It follows by testing $(\alpha_j,-1)$ that $2 C_j\le\alpha_j A_j+B_j/\alpha_j$.

The three $C_j$ sum to $m=\mu(-,+,0,+;2)$. Take $\alpha_H=2$, $\alpha_-=1/6$, $\alpha_+=6$, then multiply by six. The new row is

$$
12m\le 12A_H+3B_H+A_-+36B_-+36A_++B_+.
$$

After division by 12 the strong point gives left and right numerators $25236245671321766$ and $22452669590035026$ over the common denominator $47999999999999993831$. The excess is $0.00005799116836\ldots$. This rejects the joint square and signed histogram masses independently of the position-resolved shared law. The near-minimum point passes this particular row.

## Independent arithmetic

Run the two commands with an unpacked Adjacent checks directory as the argument.

```sh
python3 -B audit.py /path/to/adjacent-checks
python3 -B separators.py /path/to/adjacent-checks
```

The scripts use Python's standard library. The second reads only the two JSON assignments. The first imports the released LP generator to obtain ordered row coefficients. It supplies independent column decoding, marginal comparisons, all matrix constructions, a separate spectral calculation, all radical tests, integer primal evaluations and exact dual residual accounting. The saved console outputs are audit.txt and separators.txt.

- A Laurent-polynomial Weyl alternant gives the singlet membership tests and a degree-66 expansion for the Wilson coefficients. For $f=\chi_3+\overline{\chi_3}$ on $(x,y,1/(xy))$, the coefficient of $x^{p+q+2}y^{q+1}$ in the alternant times $e^f$ is the unnormalized character coefficient. The absolute tail after order 66 is bounded by $6\cdot6^{67}/67!/(1-6/68)$. The derivative with respect to $\beta/6$ adds at most another factor six. All comparison arithmetic uses rationals.
- All 7,586 coordinates and 31,358 linear inequality slacks are strictly positive for both points. Every homogeneous equality holds. The strong point has $y=19295179053749151744/47999999999999993831$. The exact dual replay gives $y\ge0.31442634232669\ldots$ after residual charge. The previous Joint dual gives $0.30821998508016\ldots$.
- All 305 listed matrix instances remain positive definite after subtracting $10^{-20}I$ in probability units. The six arrow matrices use exact rational Schur complements without rounded quotients. The 299 smaller instances include an exact repeat. Requiring both full in-plane wings and the mark vacant occurs in both the site and plane lists. All 128 tests allowing independent in-plane vacancy masks and the two allowed mark choices also pass.
- All 422 square-root comparisons pass. The smallest certified lower ratio of squared right side to squared left side is greater than 1.00104482 at parallel input $(0,-,3)$. Each radical after dividing through by the square root of source mass is rounded down to 24 decimal places.

This is a check of the released finite arithmetic. The analytic inclusion of the Wilson law, the infinite family of necessary tests, and the target inequality require separate arguments.
