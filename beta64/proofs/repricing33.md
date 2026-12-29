# Repricing and separating the four-path example

Use $B=32/5$ throughout. The [original example](../README.md#what-the-witness-establishes) fixes all 46,052 coordinates as integer numerators over the value of the unit coordinate. To test a row, form its integer dot product with those numerators. Its sign is exact. The [audit](../src/challenge33.py) also tests for repeated coefficient dictionaries within the additions and checks which rows omit all 4,128 exchange columns.

| Additional block, in row order | Rows | Negative on the example | Negative with no exchange column |
|---|---:|---:|---:|
| Directions from six | 10,836 | 378 | 378 |
| Previously unpriced mask comparisons | 2 | 2 | 2 |
| First adaptive directions | 9,410 | 9,410 | 9,410 |
| Joint comparisons | 2,381 | 2,381 | 2,371 |
| Four-path profiles | 7 | 7 | 4 |
| Follow-up adaptive directions | 5,210 | 301 | 301 |
| Principal minors | 830 | 830 | 830 |
| Updated two-coordinate directions | 987 | 42 | 42 |
| Total | 29,663 | 13,351 | 13,338 |

The 29,663 added coefficient dictionaries are pairwise distinct. Three also appear in the original list. The verifier checks the matching index pairs (35,101 and 155,784), (64,967 and 133,212), (116,372 and 155,941). These rows pass at the example. The last column certifies exclusion for *every* choice of exchange variables at fixed measured marginals. It gives no lower bound by itself when the measured coordinates also move.

## Which data transfer between couplings

The input at six consists of 15 families of search directions in [plans.json inside the direction archive](../../beta6/directions.zip). The code checks its digest and regenerates each direction at the new coupling. In particular the coefficients for the representation weights and their spectral envelopes use the 6.4 bounds. No LP multiplier at six enters the certificate.

Some plans also specify integer prices for several matrix inequalities. A price feasible at six may fail the pivot tests at $32/5$. The [support check](../src/transport33.py) retains a valid price. On failure it scales the entries by successive percentages from a fixed list, rounds down and decreases each diagonal by eight units in the integer representation. It accepts a replacement only after the original exact matrix tests pass at $32/5$. This changes 385 charged, 979 leap and 556 splice records. All 10,836 plans produce a checked row.

## New comparisons

The first adaptive block has 9,345 further directions in existing families and 65 [conditional corner tests](corner33.md). The joint block adds 20 corner tests, 26 forward tests, 1,038 [pooled output comparisons](pooled33.md), 1,281 [signed Gram comparisons](matrix33.md), 15 [joint profiles](multipath32.md) and one [translated comparison](translated33.md). A [second expansion](../src/crosscheck33.py) checks all 2,430 new corner, forward, pooled and signed Gram rows coefficient by coefficient.

The [seven additional profiles](skew33.md) use a common four-path tensor and the [integer matrix check](tensor32.md). For the [first profile](../separators/tensor33.tsv), divide the positive and negative contributions by the largest absolute coefficient and the unit numerator. The supply is about 0.02498021749248 and the demand is about 0.02644466332797. Their difference exceeds 0.00146444 in favor of the demand. This 109-term test uses only measured coordinates. Three other profiles retain signed exchanges, so their individual violations can depend on the particular choice of those exchanges.

## A three-entry obstruction

For a particularly short exclusion, take the signed histogram table $J$ of the [mark reflection argument](layer21.md). Fix crossing leg labels $0,2$ in the numerical indexing. In the reflected order use indices 19 and 74 of the 80 by 80 matrix. They select a vacant mark with exterior histogram $(3,0,0,0)$ and a high mark with histogram $(1,1,1,0)$. Symmetries identify the stored coordinates, including simultaneous conjugation of the legs. With zero-based indices the following principal matrix must be positive semidefinite.

$$
\begin{pmatrix}X&Y\\Y&Z\end{pmatrix}
=
\begin{pmatrix}x_{17928}&x_{23318}\\x_{23318}&x_{33226}\end{pmatrix}.
$$

The [exact measurements](../separators/minor33.tsv) give $X\simeq0.005260646$, $Y\simeq0.0001626162$ and $Z\simeq2.199531\times10^{-11}$. Thus $Y^2>228537XZ>0$, violating the determinant condition. Equivalently, an integer test vector $(1,-32)$ gives $X-64Y+1024Z<0$. Direction 6,197 in the zero-based repricing order uses $(19649,-10^7)$ on the same two entries. The quick check tests both vectors and the determinant. The short replay rebuilds the printed direction from the shared plans.

The [principal-minor scan](../src/minors33.py) enumerates the mark matrices for $J$, $R$ and the seven-label table, identifies repeated triples of coordinates after diagonal exchange, and tests all 23,316 distinct triples using the original rational vector. It finds 613 violations in $J$, 38 in $R$ and 179 in the seven-label table. For each violation, choose $(r,t)=(1,1)$ if $Y\ge\max(X,Z)$, $(Y,X)$ if $X\ge Z$ otherwise, and $(Z,Y)$ in the remaining case. In all three cases the example violates

$$
r^2 X - 2rtY + t^2 Z \ge 0.
$$

Holding $r,t$ fixed gives a valid linear comparison for every admissible state. The verifier clears common factors and regenerates the Gram row. Eleven rows have only two different columns after symmetry reduction. The remaining 819 have three.

## Refitting and certifying

The [search](../refit.py) works in the dual. It leaves the measured coordinates and exchange variables free to readjust subject to the finite comparisons. The first and joint searches retain different parts of the old dual and optimize over the remaining multipliers. The first uses the first 151,386 inequalities, the joint search the first 153,767. Every repriced direction is available in both. Rows beyond a checkpoint carry zero weight in its certificate.

The active search frees every positive old price and all 22,636 additions through the four-path profiles. Its exact ratio is $39437077297258219735001/100000000000704124850912$. The follow-up stage uses the numerical trial from the first partial search to propose 5,210 more comparisons and select 990 old rows for release. The all-row stage frees every multiplier on that 158,984-row list. The minor search starts from the active prices, releases 1,178 additional old rows selected using that trial and includes all 830 new two-by-two comparisons. These numerical trials are used only to choose directions and prices. They are not certified feasible assignments.

The first, joint, active, follow-up and principal-minor searches returned unknown status. We round proposed multipliers to integers and repair any positive unwanted column totals using exact multiples of the existing comparisons and equalities. The [two integer calculations](../src/results33.py) check the final weights from scratch with the [same upward rounding rule](../README.md#how-the-original-lower-bound-is-certified) as in the original program. For the first partial refit they give

$$
y\ge\frac{39064029268688456063137}{100000000001481473446238}.
$$

The joint partial refit gives $y\ge39017329988758623803787/10^{23}$. The follow-up refit gives $y\ge39213980709806699602480/100000000002602503902823$. These are feasible dual witnesses. The calculations do not establish optimality. The Wilson measure interpretation requires the analytic hypotheses of the [underlying comparisons](README.md).


### The fit with principal minors

All 830 added minor comparisons and all seven new tensor tests have positive prices in this certificate. Its integer lower ratio is $39502421329789995527617/100000000001939230740048$. The resulting strict bound is $u_L>0.50219845060722$. Multiple blocks changed at once, so the gain cannot be attributed to one family alone.

The first elimination left a positive coefficient in a cell of the tail charge. The energy comparison in [pair19.py](../src/pair19.py) bounds the total tail charge. The equality summing its cells then bounds the individual cells since they are nonnegative. Repeating the equality pass after the inequality pass makes this elimination available. Each update changes a multiplier by an integer multiple of the largest absolute coefficient of its row, so it shifts all rounded contributions by exact integers. Both summations check the resulting archive from scratch and find zero positive columns outside the unit and objective.

### Releasing every multiplier on 158,984 rows

This search freed the 10,570 signed equality weights, the normalization weight and all 158,984 inequality weights on the list through the follow-up stage. It included all 10,836 repriced directions and used 10,680 of them with strictly positive weight. All seven added tensor comparisons also have positive weights. The 830 later principal-minor rows can be appended with zero weights.

HiGHS 1.8.0 stopped at its 1,800-second limit after 94 interior-point iterations. The proposed prices initially left 641 positive totals outside the unit and objective. The correction changed 416 weights. The [stored integer certificate](../data/dualall33.zip) uses 145,149 positive inequality weights. Both column sums yield

$$
y \ge \frac{39518563272798296709331}{99999999812631168189192}.
$$

The directed lower endpoint of $t+\delta y$ starts with $0.50222066402605798286$. The checks show feasibility of the corrected dual even with upward rounding. They give neither a matching feasible primal point nor an optimality certificate.

### Updating two-coordinate directions

Two numerical trial vectors, one from the 158,984-row search with every multiplier free and one from the partial refit on 159,814 rows, were used to propose more two-coordinate tests. Neither trial is used as an admissible point. For each nonnegative triple with negative determinant, choose $r,t$ by the principal-minor rule above. Use the exact binary values of the trial coordinates for this choice. Keep tests with trial deficit greater than $10^{-9}$ times the unit mass times $\max(r^2,2rt,t^2)$. Divide the two integer entries by their greatest common divisor and omit duplicate coefficient rows.

The [resulting archive](../data/project33.zip) stores a triple of indices $p,u,v$ and two positive integers $r,t$ for each test. The [verifier](../src/minors33.py) recovers the common reflection block and constructs the vector supported on the two selected labels with entries $r,-t$. It checks that the full Gram contraction gives exactly the reduced form $r^2x_p-2rtx_u+t^2x_v$ after combining coincident indices and removing common factors. Thus the proof uses only the stored directions and the reflection argument.

There are 756 signed histogram tests, 146 seven-label tests and 85 positional tests. On the original rational assignment exactly 42 of these 987 additional rows have negative pairing. All 987 enter the final restricted refit alongside the preceding 830 tests.

The restricted search starts with the corrected weights on the 158,984-row list. It includes both groups of principal-minor tests and allows changes to selected old prices on rows with at most 42 entries. The numerical status was unknown. After integer correction the [final certificate](../data/dualproject33.zip) has 146,905 positive inequality prices, including 10,680 of the 10,836 repriced directions and all 1,817 principal-minor comparisons. The two integer verifiers agree on

$$
y\ge\frac{39520929715499485543723}{100000000000540752626562}
=\frac{1718301291978238501901}{4347826086980032722894}.
$$

The directed lower endpoint begins with $0.50222392044256675388$. The improvement over the preceding certificate is about $0.0000032564$. The exact comparisons rule out the original assignment but do not determine the optimum of this larger system.
