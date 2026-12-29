# What simultaneous one-face constraints buy at 6.4

Use the same objective $t_-+\Delta_-y$ and the same 170,833 comparisons as in the [earlier relaxation](benchmark36.md). Write $m_{35}$ for its optimal value and $m_{36}$ for the optimal value after imposing the **entire** [degree-18 one-face program](boundary35.md). Both parity sectors use the same 1,523 vertex masses. Every other original variable may readjust as well.

| Optimal value | Strict lower endpoint | Strict upper endpoint |
|---|---:|---:|
| $m_{35}$ | 0.50248147720298 | 0.50248153281360 |
| $m_{36}$ | 0.50248342584122 | 0.50248348788262 |

Subtracting opposite endpoints gives

$$
0.00000189302762 < m_{36}-m_{35} < 0.00000201067964 .
$$

This rules out the entire earlier low-score region, including assignments that could move far from the previous trial. The full program still admits a point well below the proposed target of about 0.52776954201452. **Both upper endpoints concern relaxation values only.** Neither point is claimed to arise from a Wilson measure. The lower bound on $u_L(6.4)$ depends on the [analytic arguments](README.md) for even periodic side length $L\ge4$.

## What was optimized

The [equivalent formulation](cone36.md) replaces 288 unknown higher moments by positive matrix measures with 90 scalar equations. Both sectors include all diagonal and off-diagonal entries of $S_0,S_1,S_2,W$ and the polynomial matching condition. The [search](../solve36.py) used 10,904 nonnegative weights for candidate atoms and the rank-one terms in $D_+,D_-$. It included the 10,570 old equations, normalization and 170,833 inequalities in one solve. None of the 45,967 nonempty original columns or 181,404 original multipliers were held at their earlier values. The 85 empty columns have no effect on the objective or constraints.

A finite set of directions restricts the numerical trial. The two proofs below apply to the continuous program with arbitrary support. They use independent directions of comparison, so no claim about optimality of the numerical solve is needed.

HiGHS reached its 128-iteration limit with a reported relative primal-dual gap of about $1.0443\cdot10^{-6}$. It ignored 159,688 small entries in the search. The trial scored about 0.5024834878826183 and had one negative coordinate. All checks on the original rows use the full integers.

## Lower bound for every extension

The [price search](../polish36.py) extracts a symmetric matrix price from each set of matching equations. Off-diagonal coefficients are halved to give the trace pairing. The [interval checker](../src/cone36.py) requires both sandwich signs and proves positivity of the full matrix polynomial throughout $[-1,1]$ by exact Bernstein subdivision. It projects each successful price onto the original vertex coordinates. Two accumulation orders must give identical upward-rounded integer rows.

| Certificate | Terminal intervals, even and odd | Nonzero vertex coefficients | Positive inequality multipliers | Strict floor |
|---|---:|---:|---:|---:|
| Direct | 1 and 19 | 1,523 | 156,702 | 0.50248205622270 |
| Refined | 1 and 75 | 1,015 | 156,701 | 0.50248342584122 |

After the unrestricted solve a second search adjusted the odd matrix price and 21 multipliers on rows supported entirely on the vertex coordinates. It used 20 passes of eigenvalue tests to choose directions. The refined certificate spends zero on the even price and on the direct supporting row. Both projected rows are negative at the earlier feasible point and positive at the new one.

Two [integer evaluations](../src/results33.py) check every column after upward rounding and give the respective lower bounds on $y$

$$
\frac{39708511482860067266910}{100000000000623779418343},
\qquad
\frac{39709506755438721868206}{100000000000623779418343}.
$$

The two appended rows in the replay are consequences of the continuous program. The upper certificate below checks simultaneous extension itself. These two rows alone need not describe the set of extendible points.

## A feasible point for the entire program

The [rational repair](../recover36.py) changes every original trial coordinate by less than $3\cdot10^{-12}$ in absolute value. The [checker](../src/solution36.py) verifies strict positivity of all 46,052 corrected coordinates, the normalization, all 10,570 equalities and every original comparison. Exactly 460 comparisons are tight. Relative to the earlier **feasible** point the sum of absolute changes over the vertex masses lies between 0.03095338346 and 0.03095338347. This measures the distance between the two particular points. Other solutions can move by different amounts.

The charge at the corrected point is

$$
y=\frac{15361888801251695389081787}{38685626227668133590597632}.
$$

The even and odd blocks admit positive representations with 60 and 12 rank-one terms respectively. For each block the [inverse residual test](cone36.md#verifying-actual-moment-extensions) encloses the true character coefficients. It proves that exact positive weights exist, all above $10^{-8}$ in the even block and $1.7\cdot10^{-6}$ in the odd block. These are weights for the archived rational directions, with repeated locations allowed. Their polynomial moment equals $W$, so $D_+=D_-=W/2$ works. The same atoms fill in every moment of orders 3 through 18. Both Hankel and localizing matrices in each sector are sums of positive Gram matrices. This proves feasibility without a tolerance on a matching equation.

## Which sector matters

If only the odd sector is added, the refined lower certificate still applies. Its floor and the joint feasible point differ by less than 0.00000006204140. This bounds the possible additional improvement from enforcing the even sector on top of the odd sector. In the reverse order the earlier feasible point already admits an even extension, limiting the gain from the even sector alone to less than 0.00000005561062.

A higher bound beyond the new upper endpoint needs information outside this relaxation. One candidate is to keep two neighboring face traces in a common matrix measure and match mixed moments as well as the one-face marginals. The current calculation makes no claim that this stronger problem excludes the new point.

The [uniform extension](exp36.md) proves that the same endpoints hold with the true exponential, including when all higher moments are required to come from one positive measure.

## Replay and archive

The [reproduction guide](../../REPRODUCING.md#joint-moment-search-at-64) gives both the exact replay and optional numerical commands. The [numerical trial](../search/trial36.npz) allows a restart before rational repair and price refinement. The [certificate archive](../data/moments36.zip) contains seven JSON records. The signed search vector uses a common dyadic denominator. The feasible vector uses its unit coordinate as denominator. Each atomic record stores the coordinate scale, rational directions and locations, a second denominator, proposed weights and an approximate inverse. The direct and refined matrix prices have separate multiplier vectors. The second vector includes a zero in the position of the first supporting row.
