# Four paths at β = 6.4

The proposed finite-volume bound for the normalized SU(3) Wilson plaquette is

$$
u_L(6.4)>0.50249267916273.
$$

This is conditional on the [analytic arguments](proofs/README.md). The arithmetic is reproducible. The physical setting is the isotropic four-dimensional periodic hypercube with even $L\ge4$, Haar probability and one Wilson weight per unoriented plaquette. Neither a proof of the full target nor a calculation of an exact optimum is claimed.

The [overlap calculation](proofs/overlap40.md) keeps a common distribution on all 19 local links across the three reflection planes. A conditional test rejects the four saved matrix measures. A new joint law preserves the earlier best vertex data. A [second joint law](data/join40.zip) and lattice refit bring the feasible score below 0.50591444607795. Even optimizing this relaxation leaves more than 86.46% of the gap to the target. The physical lower certificate is unchanged.

The [complex four-face program](proofs/trace39.md) couples both axial sectors, allowing correlations between real and imaginary parts on different faces. The [latest certificate](data/fine39.zip) uses the refitted linear prices and finer Hermite contacts. It beats the feasible real-trace score by more than 0.00000566267902. The [full feasibility check](proofs/ceiling39.md) matches all 5,868 entries with one measure while satisfying all 171,312 inequalities. This relaxation cannot prove the full target. A [separate projection](proofs/projection39.md) tests what can be reached using only the earlier combinations of the nonvertex constraints.

The [four-face price](proofs/plane38.md) uses a single positive matrix measure for both opposite pairs. Its [integer certificate](data/full38.zip) raises the lower endpoint by 0.00000061232709 at the displayed precision. The two-face feasible point then proves a gain above 0.00000048869360 in the minimum, with all earlier variables free.

The [full refit](proofs/two37.md#full-joint-refit) matches both opposite faces with one matrix measure. It allows all earlier coordinates and the new weights to move simultaneously. The [price](data/full37.zip) raises the certified lower bound by 0.00000123393294 relative to the one-face certificate. Its separation from the one-face **upper** endpoint gives a strict gain above 0.00000117189154 in the relaxation itself.

## Verification

Run from the repository root with assertions enabled. The [installation and replay guide](../REPRODUCING.md) lists the requirements. Only the last two commands use NumPy.

~~~sh
python3 -I -B -S beta64/run_checks.py --quick
python3 -I -B beta64/run_checks.py --short
python3 -I -B beta64/run_checks.py
~~~

The short calculation derives five explicit inequalities and reproduces their tab-separated coefficients and measurements byte for byte. The last command also regenerates the full finite system. Expect **FOUR PATHS PASS**. The SHA-256 manifest covers the 6.4 sources, parameters, proofs and the reused geometry files. The repricing code checks the hash of the shared direction archive at six.

## Simultaneous moment constraints

The [joint refit](proofs/solution36.md) brackets the minimum after all 288 missing entries and all the earlier variables can change together. The [archive](data/moments36.zip) includes the signed search point, a corrected rational point, both positive moment representations and two lower certificates.

| Relaxation at $32/5$ | Strict lower endpoint | Strict upper endpoint |
|---|---:|---:|
| Previous 170,833 inequalities | 0.50248147720298 | 0.50248153281360 |
| All previous constraints and the full one-face program | 0.50248342584122 | 0.50248348788262 |
| Full joint measure for two opposite faces | 0.50248465977416 | 0.50248478340765 |
| Real traces on all four incident plane faces | 0.50248527210125 | 0.50248701648371 |
| Complex traces on all four incident plane faces | 0.50249267916273 | 0.50591444607795 |
| Shared local links on all three reflection planes | 0.50249267916273 | 0.50591444607795 |

The last two rows use the same lower certificate and the same feasible point. Equality of their minima is open.

The [four-face witness](proofs/plane38.md#measuring-the-increase-after-readjustment) satisfies all original rows and has a common measure on 666 symmetry classes of quadruples. The gain over two faces lies strictly between 0.00000048869360 and 0.00000235670955. The same data admit a continuous positive definite density, so adding more moments with no additional measurements cannot go beyond this witness.

A [complex-trace square](proofs/phase38.md) couples the two axial sectors through the imaginary part of one plane trace. It rejects the four-face witness and all normalized vertex vectors within $\ell^1$ distance 0.00095564. This test is outside the real four-face program. It follows from the complex one.

The upper endpoints apply only to the optimization problems. They give no physical upper bound. The one-face program raises the minimum by more than 0.00000189302762. Its odd sector alone proves the one-face lower endpoint. Adding the even sector can increase that minimum by less than 0.00000006204140.

The [two-face program](proofs/two37.md#measuring-the-change-in-the-minimum) then increases the minimum by strictly between 0.00000117189154 and 0.00000135756643. The [witness archive](data/point37.zip) supplies two rational points, each with a common measure in both sectors. For each point the [verifier](src/upper37.py) proves strict positivity of all 180 weights for the true exponential using integer enclosures. This limits the improvement obtainable from higher mixed moments of the same measure alone.

A [three-face square](proofs/third37.md) fails at both two-face witnesses. At the tighter point the squared cross term exceeds the Cauchy–Schwarz limit by more than 1.265%. The [joint four-face program](proofs/plane38.md) matches all 256 ordered products in 55 symmetry classes. Its 113 checked inequalities each reject both points. The first excludes a normalized vertex neighborhood of radius 0.0013213712 in $\ell^1$ around the tighter witness.

The [whole one-face program](proofs/cone36.md) has an equivalent formulation with 90 scalar equations and positive matrix measures. The previous rounded trial has an exact 60-column representation for its even block and a negative quadratic form in the odd block. The [checker](src/cone36.py) verifies both statements.

The [exact rational point](proofs/benchmark36.md) shows that the 170,833-row minimum lies strictly between 0.50248147720298 and 0.50248153281360. A continuous price separates that point from the full one-face program by more than 0.000525873 in the sum of absolute changes to the vertex masses.

### If the exponential is exact

The [uniform extension](proofs/exp36.md) proves the same two endpoints for a true exponential moment. The [checker](src/exp36.py) allows every value of the weight function throughout its error interval at all 65 distinct locations at once. With the same four matrix observables, increasing the order of the one-face moments cannot move the floor beyond 0.50248348788262.

### An obstruction beyond one face

The [opposite-face square](proofs/opposite36.md) rejects that same point using 131 vertex coordinates. Its two-by-two matrix violates the Cauchy–Schwarz inequality by a factor above 2.70536 in the squared comparison. The replay checks the violation separately. The [two-face price](proofs/two37.md) treats all 180 matching equations simultaneously. The [first certificate](data/first37.zip) adjusts 20 earlier vertex prices and the two matrix prices. The [wider search](proofs/two37.md#strict-increase-after-readjustment) clears the one-face ceiling. Its [lower certificate](data/wider37.zip) rules out every score at or below 0.50248352130064. Releasing every signed equation in the [next price search](proofs/two37.md#all-signed-equations-in-the-price-search) raises that floor to 0.50248370125505.

## Local moment tests

The [block extension](proofs/layer35.md) adds 5,380 rows. The [data](data/blocktests35.zip) include the profiles, rounded trial and an exact local example. The replay checks both sign tables, all 221 cube transition rows by a separate formula, and a strict obstruction on 1,167 neighboring coordinates. The earlier lower certificates extend with zero prices on additional rows.

The [unrestricted block refit](data/blockprice35.zip) uses 170,833 inequalities, 10,570 equations and one normalization. All 181,404 multipliers can readjust subject to the inequality signs. The 45,967 nonempty columns include the cube masses, neighboring marginals and transfer terms. No trial value is fixed.

HiGHS reached its 125-iteration limit. The reported relative primal-dual gap was 1.018e-06. It omitted 158,781 small matrix entries from the floating-point search. Both integer verifiers use the full matrix. Directed correction gives $y=39708090721267143796035/99999999999845288050306$ with no positive auxiliary residual. The certified result uses 156,702 positive inequality prices, including 5,146 of the 5,380 additions. See the [breakdown](proofs/layer35.md) and the separate [one-face moment enclosure](proofs/boundary35.md).

### Restarting from the numerical trial

The [primal data](data/search35.zip) store all 46,052 floating-point values as exact dyadic fractions. The [restoration instructions and two further tests](proofs/follow35.md) include an example on the rounded trial where both single-contact matrices are positive definite but the joint test fails. These directions are for further search. They do not enter the 170,833-row refit. The signed primal vector has five tiny negative entries, and no primal feasibility claim is made.

## Testing a shared cube

The [new calculation](proofs/layer34.md) adds 4,652 indexed rows including 341 distinct tests on one cube. The [individual profiles](proofs/cube34.md) and [joint test](proofs/cubeall34.md) constrain projections of the common state. They leave open whether a full compatible density operator exists.

A partial refit uses 165,301 rows. The first 4,500 added rows cover 242 cube profiles, 440 two-channel tests, 413 triple-channel tests and 3,405 reflection directions. The search released 63,896 prices including all equalities and normalization, and reached its 130-iteration limit. The exact repair uses positive prices on 242, 440, 327 and 3,348 rows in those four blocks. Both integer checks give $y=39533536416147211490441/100000000485324992698357$ with no positive residual on an auxiliary coordinate. The [profile archive](data/cubetests34.zip) includes the subsequent 99 joint cube and 53 additional reflection directions.

The [unrestricted refit](data/cubeallprice34.zip) uses all 165,453 inequalities, 10,570 equalities and one normalization. All prices are free to adjust, subject to nonnegativity for inequality prices. The primal search permits the orbit masses, neighboring marginals, color channels and transfer terms to change together. It uses 45,967 columns with nonzero entries out of the 46,052 coordinates.

HiGHS reached the limit of 125 iterations. The solver discarded 148,492 small floating-point entries. Both integer checks use the complete rows, including those entries. After the directed correction, the exact value is $y=6600984437893148766376/16666666666620378116035$ with no positive residual on auxiliary coordinates. Of the 151,556 positive inequality prices, the seven blocks in [the cube and color summary](proofs/layer34.md) contribute 240, 440, 413, 3,345, 99, 50 and 1 respectively. A positive price counts use in this certificate. It does not measure the improvement attributable to that row.

## Repricing at 6.4

The [new calculation](proofs/repricing33.md) adds 29,663 indexed comparisons to the 131,138-row system. It keeps the 46,052 coordinates, including every signed transfer represented by nonnegative columns. The exact assignment at $u\simeq0.50295197378$ violates 13,351 additions. Of those, 13,338 depend only on the measured coordinates. Changing exchange variables alone cannot satisfy them.

| Checkpoint | Inequalities available | Positive inequality prices | Strict lower bound |
|---|---:|---:|---:|
| Original four-path calculation | 131,138 | 97,910 | 0.50138151809077 |
| Joint partial refit | 153,767 | 115,648 | 0.50153090475060 |
| First partial refit | 151,386 | 112,653 | 0.50159516875173 |
| Follow-up partial refit | 158,984 | 120,410 | 0.50180152053460 |
| Active prices and seven tensor tests | 153,774 | 111,936 | 0.50210852911363 |
| Partial refit with all 830 added minors | 159,814 | 119,673 | 0.50219845060722 |
| Every multiplier free on the 158,984-row list | 158,984 | 145,149 | 0.50222066402605 |
| Updated two-coordinate tests | 160,801 | 146,905 | 0.50222392044256 |
| Partial refit with conditional cube profiles | 165,301 | 151,247 | 0.50224126856269 |
| Every multiplier free with all six faces | 165,453 | 151,556 | 0.50234085921456 |
| Every multiplier free with block moment tests | 170,833 | 156,702 | 0.50248147720298 |
| Direct price from both moment sectors | 170,834 | 156,702 | 0.50248205622270 |
| Refined odd price after the joint fit | 170,835 | 156,701 | 0.50248342584122 |
| First joint two-face price | 170,836 | 156,701 | 0.50248344269722 |
| Wider two-face search | 170,837 | 156,701 | 0.50248352130064 |
| All signed equations in the price search | 170,838 | 156,682 | 0.50248370125505 |
| Joint measure after full refit | 170,839 | 156,707 | 0.50248465977416 |
| 113 four-face squares and a fresh marginal price | 170,953 | 156,820 | 0.50248482514342 |
| Joint four-face price on the continuous domain | 170,954 | 156,823 | 0.50248491653358 |
| Refined joint price on six subintervals | 170,955 | 156,823 | 0.50248495471409 |
| Price after simultaneous four-face refit | 170,956 | 156,827 | 0.50248527210125 |
| First complex-trace price | 171,007 | 156,723 | 0.50248794925187 |
| Second complex-trace price | 171,079 | 156,741 | 0.50248833705790 |
| Complex-trace price with discriminant tests | 171,154 | 156,744 | 0.50248840850002 |
| After the joint lattice fit | 171,239 | 156,762 | 0.50249207414271 |
| Finer complex-trace contacts | 171,312 | 156,757 | 0.50249267916273 |

The two one-face row counts refer to the exact verification. Each adds one supporting inequality derived from the whole continuous program. Both arise from the same simultaneous search. The stronger certificate gives the direct supporting inequality zero weight.

The [160,801-row certificate](proofs/repricing33.md#updating-two-coordinate-directions) uses all 1,817 principal-minor comparisons and 10,680 repriced directions. The [158,984-row search](proofs/repricing33.md#releasing-every-multiplier-on-158984-rows) freed every multiplier and stopped at the time limit. The lists of 159,814 and 160,801 inequalities were tested with partial refits. Their values depend on which older weights were allowed to change. Each certificate applies to the entire augmented system by giving the remaining rows weight zero. [The exact checks](src/results33.py) recompute every column twice. All columns other than the unit and objective have nonpositive totals after upward rounding.

### A short way to rule out the assignment

The [three-entry obstruction](proofs/repricing33.md#a-three-entry-obstruction) uses a two-by-two reflection matrix. Its diagonal entries are approximately 0.005260646 and 0.00000000002199531. The off-diagonal entry is approximately 0.0001626162. Its square exceeds the product of the diagonal entries by a factor greater than 228,537. The [quick check](run_checks.py) proves the strict inequality with integers. This ratio describes only this submatrix.

## From four paths to one inequality

Take the four three-link spatial paths around a marked link. A subset of the paths is a mask with cyclic bits $1,2,4,8$. Fix the parallel labels and let $a,b$ describe the two ordered temporal arm masks. Let $s,l$ describe the spatial face masks at the two ends of the slab. The [tensor argument](proofs/tensor32.md) uses a single $A_{ab;sl}$ symmetric within each pair and under interchange of the pairs. At fixed $s,l$ the matrix on $a,b$ is positive semidefinite. Its sum over $s,l$ is the measured arm matrix $W$. Unmatched entries can be signed.

To get a necessary inequality for an insertion $F$, choose $K$ antisymmetric under pair interchange and a weight $Y$ such that
$$
[F_{sl;ab}+K_{sl;ab}-Y_{ab}]_{a,b}\succeq0
\quad\text{for every }s,l .
$$
Contract with the corresponding slices of $A$. The $K$ term cancels, giving $\langle F,A\rangle\ge\langle Y,W\rangle$. An insertion also needs open representation indices. Its signed transfers are separate variables linked to the same slab, with reflected and translated views identified. This is a necessary projection. Passing the finite tests gives no general extension theorem.

**The incoming example.** The 41,924 original coordinates fix a candidate with $u\simeq0.50291069438$. Changing only its exchange variables gives a control passing 120,156 selected inequalities and further matrix tests. A simultaneous insertion on opposite masks 1 and 2 requires 272 positive matrices of order 16, checked with integer pivots. Combining the resulting inequality with two allocation comparisons and word bounds eliminates all 4,128 nonnegative columns for the 2,592 real exchange cells. The [resulting 136-coordinate row](separators/incoming.tsv) excludes every repair at fixed original coordinates.

| Example and row | Terms | Supply | Demand |
|---|---:|---:|---:|
| [Incoming](separators/incoming.tsv) | 136 | 0.03717783646475 | 0.04070710197614 |
| [Final example, mask 1](separators/mask1.tsv) | 284 | 0.00024327260541 | 0.00024327320437 |
| [Final example, mask 5](separators/mask5.tsv) | 143 | 0.00034346311655 | 0.00034372723355 |
| [Same example, common tensor](separators/tensor33.tsv) | 109 | 0.02498021749248 | 0.02644466332797 |
| [Same example, two-by-two minor](separators/minor33.tsv) | 3 | 0.00000002033247 | 0.00000063904912 |

Each table encodes $\sum_j c_jx_j\ge0$. Positive contributions give supply, negative contributions give demand after taking their absolute value, and both are divided by $\max_j|c_j|$. Decimal values here are rounded. The incoming excess of approximately 9.49% describes this one inequality.

## How the original lower bound is certified

Write $h=\operatorname{Re}\operatorname{Tr}(U)/3$, $t=(\log\int e^{\beta h}\,dU)'$, $\delta=t'/t$ and $y=(u_L-t)/\delta$. The goal $y\ge72t^6$ would give $u_L\ge0.527769542014519236\ldots$ at this coupling.

[The replay](src/replay.py) rebuilds 46,052 nonnegative variables, 10,570 homogeneous equalities, the normalization $x_{\mathrm{one}}=1$, and 131,138 indexed inequalities. The column named one has zero-based index 2889. The indices include repeated directions. The calculation uses directed rational spectral bounds at $32/5$, independently of the objective at six.

For each row $r_i$, take the stored integer weight $a_i$ divided by $\max_j |r_{ij}|$. Inequality weights must be nonnegative. The normalization weight $b$ is unrestricted. Round each weighted coefficient upwards before summing. Since the variables are nonnegative, the resulting column totals $q$ satisfy $q^\top x\ge b$. The two evaluators in [verify24.py](src/verify24.py) and [verify27.py](src/verify27.py) check the same reconstructed rows with different integer summations. Away from the normalization and objective columns every total is nonpositive, and $q_y>0$. Thus

$$
y\ge\frac{b-q_{\rm one}}{q_y}=
\frac{38908773888356113962441}{10^{23}} .
$$

The outward lower endpoint for $t+\delta y$ begins with 0.50138151809077462145. The proof has 97,910 positive inequality multipliers. Numerical optimization proposed weights and returned unknown status on the final solve. The integer checks after correction establish the finite implication independently of solver status.

## What the witness establishes

The rational vector in the original 131,138-row program has

$$
y=\frac{9611997732409174399451071031}{24000000000000050559000000000}.
$$

It passes the priced program, the additional continuous and slope checks in the verifier, 18 full arm matrices, 12 common Gram matrices and 288 axial matrices. It also has an [exact joint distribution](proofs/translated32.md) of both ordered arm masks and the four binary corner labels in each of the 18 symmetry classes. This sums out the forward exterior bit and unresolved labels. Hence the infimum in the finite list lies in

$$
0.50138151809077 < \inf u_{\mathrm{finite}} < 0.50295197378003 .
$$

This interval refers only to the original list. The upper endpoint gives no upper bound on the physical plaquette or on the new finite infimum. The two conditional mask tests and the new tensor comparison all belong to the extension. Whether different measured marginals could satisfy all the added tests at the same objective remains open.

## Data layout

The [certificate archive](data/certificate.zip) contains the old weights, rational vector, binary corner distribution and two original unpriced inequalities. The [coordinates archive](data/coordinates.zip) contains the original coordinate dictionary and incoming example. The [new directions](data/repricing33.zip), [follow-up directions](data/follow33.zip), [updated minor directions](data/project33.zip), [initial integer prices](data/prices33.zip), [refined prices](data/refined33.zip) and [shared source directions](../beta6/directions.zip) preserve the refit. Exact integer numerators can exceed ordinary spreadsheet precision. The [five tables](separators) allow inspection without loading the complete model. File numbers in source module names identify stages of the calculation.

## Refit archives

- [Follow-up partial refit](data/dualfollow33.zip) on 158,984 inequalities certifies $u_L>0.50180152053460$.
- [Partial refit with all 830 added minors](data/dualminor33.zip) on 159,814 inequalities certifies $u_L>0.50219845060722$.
- [Every multiplier free on the 158,984-row list](data/dualall33.zip) on 158,984 inequalities certifies $u_L>0.50222066402605$.
- [Updated two-coordinate tests](data/dualproject33.zip) on 160,801 inequalities certifies $u_L>0.50222392044256$.
- [Partial cube refit](data/cubeprice34.zip) on 165,301 inequalities certifies $u_L>0.50224126856269$.
- [Unrestricted cube refit](data/cubeallprice34.zip) on 165,453 inequalities certifies $u_L>0.50234085921456$.
- [Unrestricted block refit](data/blockprice35.zip) on 170,833 inequalities certifies $u_L>0.50248147720298$.
- [Simultaneous moment certificates](data/moments36.zip) include both lower improvements and the feasible joint point. The [checker](src/solution36.py) uses the same vertex masses in both sectors.
