# A rigorous benchmark for the comparison without the moment program

Let $m_{35}$ be the minimum of $t_-+\Delta_-y$ over the 46,052 nonnegative coordinates satisfying the normalization, 10,570 signed equations and 170,833 indexed inequalities of the [block calculation](layer35.md). The constants are the same rational lower endpoints used in the certificate. The [dual replay](../src/results33.py) and a [new exact point](../data/benchmark36.zip) give

$$
 0.50248147720298 < m_{35} < 0.50248153281360 .
$$

**This upper bound applies only to the minimum of a relaxation.** It gives no upper bound for a physical plaquette average. It limits how much more one could prove by improving multipliers on that list alone.

## Verification

The [checker](../src/benchmark36.py) divides all entries of the integer vector by the entry for the unit. All 46,052 coordinates are strictly positive. All 10,570 equations vanish exactly. Of the 170,833 comparisons, 460 are tight and the rest are strictly positive. The charge is

$$
 y=\frac{245781427069818306196102185}{618970019642690137449562112}.
$$

The largest coordinate change relative to the [signed numerical trial](follow35.md) is below $4.281\cdot10^{-11}$. The numerical trial itself had negative entries.

## Detecting a real obstruction

The same [even-sector basis](../data/split36.zip) works for the repaired point. Its 60 positive weights are obtained by solving the matching equations at the new right-hand side. All remain above $7\cdot10^{-7}$ by the interval residual check.

The odd sector fails a [continuous matrix inequality](cone36.md). The price in the benchmark archive uses a zero even block. For the odd block the full degree-18 polynomial passes the exact positive semidefinite test on 51 terminal intervals, and both endpoint price matrices are positive semidefinite. The two orbit accumulations give the same integer row $r$. At the rational point $x$,

$$
 -r\cdot x > 0.000525873\,\max_j |r_j|.
$$

The same inequality holds on the rounded trial of the preceding calculation. Therefore every joint extension requires more than 0.000525873 in total absolute changes to the 1,523 vertex masses from either center. Excluding one feasible point by itself would leave open the possibility of a different point with the same objective. The upper endpoint above allows a separate test of strict improvement in the minimum.

## Finding the point

The optional [recovery script](../recover36.py) uses integer elimination. Among the trial's nearly tight inequalities it chooses 382 capacity rows, 36 signed corner rows and 21 further boundary rows to treat as equalities. In each of 20 pairs of reinsertion inequalities the two integer left sides add to a form with nonnegative coefficients. Set the first to zero so the second follows by nonnegativity. These are choices made for finding a primal point only. No such restriction is used in the lower-bound search.

Choose short equations and pivots occurring in few remaining equations. The program never pivots on the unit. Cross-multiplication, removal of common divisors and rational back substitution preserve the constraints. In the remaining free coordinates, a small linear program minimizes the sum of absolute corrections. It adds violated constraints in batches. Finally round the changes, back-substitute again with fractions and clear denominators. The final check uses the original signed and integer rows and makes no assumption about the accuracy of the linear solver.
