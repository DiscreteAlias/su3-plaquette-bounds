# Four paths at β = 6.4

The proposed finite-volume bound for the normalized SU(3) Wilson plaquette is

$$
u_L(6.4)>0.50138151809077.
$$

This is conditional on the [analytic arguments](proofs/README.md). The arithmetic is reproducible. The physical setting is the isotropic four-dimensional periodic hypercube with even $L\ge4$, Haar probability and one Wilson weight per unoriented plaquette. Neither a proof of the full target nor a calculation of an exact optimum is claimed.

## Verification

Run from the repository root with assertions enabled. The [installation and replay guide](../REPRODUCING.md) lists the requirements. Only the last two commands use NumPy.

~~~sh
python3 -I -B -S beta64/run_checks.py --quick
python3 -I -B beta64/run_checks.py --short
python3 -I -B beta64/run_checks.py
~~~

The short calculation derives the three explicit inequalities and reproduces their tab-separated coefficients and measurements byte for byte. The last command also regenerates the full finite system. Expect **FOUR PATHS PASS**. The SHA-256 manifest covers the 6.4 sources, parameters, proofs and the reused geometry files in the original certificate.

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

Each table encodes $\sum_j c_jx_j\ge0$. Positive contributions give supply, negative contributions give demand after taking their absolute value, and both are divided by $\max_j|c_j|$. Decimal values here are rounded. The incoming excess of approximately 9.49% describes this one inequality.

## How the lower bound is certified

Write $h=\operatorname{Re}\operatorname{Tr}(U)/3$, $t=(\log\int e^{\beta h}\,dU)'$, $\delta=t'/t$ and $y=(u_L-t)/\delta$. The goal $y\ge72t^6$ would give $u_L\ge0.527769542014519236\ldots$ at this coupling.

[The replay](src/replay.py) rebuilds 46,052 nonnegative variables, 10,570 homogeneous equalities, the normalization $x_{\mathrm{one}}=1$, and 131,138 indexed inequalities. The column named one has zero-based index 2889. The indices include repeated directions. The calculation uses directed rational spectral bounds at $32/5$, independently of the objective at six.

For each row $r_i$, take the stored integer weight $a_i$ divided by $\max_j |r_{ij}|$. Inequality weights must be nonnegative. The normalization weight $b$ is unrestricted. Round each weighted coefficient upwards before summing. Since the variables are nonnegative, the resulting column totals $q$ satisfy $q^\top x\ge b$. The two evaluators in [verify24.py](src/verify24.py) and [verify27.py](src/verify27.py) check the same reconstructed rows with different integer summations. Away from the normalization and objective columns every total is nonpositive, and $q_y>0$. Thus

$$
y\ge\frac{b-q_{\rm one}}{q_y}=
\frac{38908773888356113962441}{10^{23}} .
$$

The outward lower endpoint for $t+\delta y$ begins with 0.50138151809077462145. The proof has 97,910 positive inequality multipliers. Numerical optimization proposed weights and returned unknown status on the final solve. The integer checks after correction establish the finite implication independently of solver status.

## What the witness establishes

The rational vector in the final program has

$$
y=\frac{9611997732409174399451071031}{24000000000000050559000000000}.
$$

It passes the priced program, the additional continuous and slope checks in the verifier, 18 full arm matrices, 12 common Gram matrices and 288 axial matrices. It also has an [exact joint distribution](proofs/translated32.md) of both ordered arm masks and the four binary corner labels in each of the 18 symmetry classes. This sums out the forward exterior bit and unresolved labels. Hence the infimum in the finite list lies in

$$
0.50138151809077 < \inf u_{\mathrm{finite}} < 0.50295197378003 .
$$

The upper endpoint gives no upper bound on the physical plaquette. The last two rows in the table hold under an additional requirement of positive semidefinite arm matrices conditional on each corner mask. They fail at these measured marginals for every choice of hidden corner distribution. They are **outside** the 131,138-row list. Whether the translated probabilities and signed transfers can change together to repair this failure at the same objective remains open.

## Data layout

The [data directory](data) contains 176 JSON members grouped in 14 ZIP files. The verifier reads each member in memory. The [certificate archive](data/certificate.zip) contains the final weights, final vector, binary corner distribution and the two unpriced inequalities. The [coordinates archive](data/coordinates.zip) contains the original coordinate dictionary and incoming example. Exact integer numerators can exceed ordinary spreadsheet precision. The [three tables](separators) allow inspection without loading the complete model. File numbers in source module names identify stages of the calculation.
