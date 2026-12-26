# Four hundred reflections for four-dimensional SU(3)

Research record of 26 December 2026. Start with Lunars-SU3-Conditional.pdf. This package includes the original cube archive, all three new reviews, integer proofs and the source of the new note.

At β = 6 the lower certificate gives **y > 0.32296261844856** and **u_L > 0.47212321132153**. The target is y ≥ 72t⁶ = 0.40972128200857… . The assumptions are the isotropic Wilson measure, even periodic four-dimensional hypercube with L ≥ 4, probability Haar measure, and one exponential of β Re Tr / 3 per unoriented face. The exact arithmetic takes the analytic kernel, transfer, symmetry and reflection arguments as premises.

## Replay

In the unpacked directory use Python 3.11 or later, with assertions enabled. No network or optimizer is needed. The sparse expansions require substantial RAM and may take several minutes.

~~~sh
python3 -B run_checks.py
python3 -B run_checks.py --independent
python3 -B run_checks.py --history
~~~

The first command checks the manifest, reconstructs the prior model and principal witnesses, tests the new spectral constants and all five new dual certificates, then checks the obstruction evidence. The second also reruns the independent reviews. The third adds the original cube replay. To check that original archive in depth, see prior/README.md. The files under checked record separate runs of the proof and independent scripts.

To repeat the numerical lower-bound search with NumPy and SciPy 1.17, run either command below. The second uses every linear inequality at once and can take considerably longer. The discovery program uses SciPy's private HiGHS interface. The input data and proof identities are independent of this interface.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B optimize.py --stage last
OPENBLAS_NUM_THREADS=1 python3 -B optimize.py --stage last --all-rows --seconds 1200
~~~

The search solves linear outer approximations. A proposed dual multiplier set becomes a lower certificate only after checking every sign and charging every residual rationally. An approximate minimizing vector is insufficient for an obstruction. Some calls returned an unknown postsolve status and small negative coordinates. No such vector is used as a feasible point.

## Recorded relaxations

The stored linear tests include selected integer directions of matrix inequalities. One can require the complete 34 order-16 four-wing matrices, the complete 34 order-four signed cube slices and the 400 order-four conditional forms in addition to these rows. Each lower bound below applies with all these cones imposed. Other legacy families are finite selections. The cap and channel inequalities have continuous parameters. In the lower certificates the stored row descriptors specify which parameters were used.

| Dual record | Linear inequalities | Verified lower y | Verified lower u_L |
|---|---:|---:|---:|
| Prior, with table budgets | 51,113 | .32034911 | .47172190 |
| first | 55,960 | .32173213 | .47193426 |
| refined | 62,549 | .32257229 | .47206327 |
| fifth | 65,018 | .32274953 | .47209049 |
| penultimate | 67,246 | .32286318 | .47210794 |
| last | 69,454 | .32296261 | .47212321 |

The new models have 44,720 nonnegative columns and 12,602 homogeneous equations in addition to mass normalization. Every old marginal was free in the lower-bound search. The last numerical pass chose 17,968 rows. All stored new conditional matrix and cap support rows were included in this pass. In the exact dual 9,908 equality weights and 15,322 inequality weights are nonzero. The 1,146 charged conditional directions cover all 119 orbits and hence all 400 ordered matrices. If an orbit is represented once, its dual form can equivalently be split uniformly among its ordered copies by the index permutations. No exact conic optimum is asserted.

## What each file checks

- origin.py rebuilds all 51,113 previous tests, the 34 four-wing matrices and the 34 signed face matrices using prior/. It reconstructs the 400 signed forms directly from ordered labels.
- upgrade.py verifies the new character bounds. It constructs all cap variables and their projection equations, conditional signed quadratic forms, directed and paired cap supports and projected channel rows. Exterior histograms use (vacancy, fundamental, dual, degree at least two). Every label count and square word is an ordered mass unless explicitly grouped.
- deeper.py appends further separating directions from the existing joint laws and transfer inequalities. The compressed JSON files in evidence/ give first the batches of conditional choices, optionally extra rounds of choices, then the selected indices and the integer dual. The dual triple contains a common denominator, a normalization multiplier numerator and a sparse map indexed by equations followed by inequalities. All rows are rebuilt from the choices.
- certify400.py and status.py check the exact accumulation, probability budgets, changes in the objective, every matrix family claimed for each witness and the old failure counts. The signed cube stores (1+T)/2 for a coordinate without an equal opposite pair. These entries require decoding before any matrix test.
- continuous.py tests all real supports and pairing weights for the specified fixed input events. For a > 0 use R = ak/(1−k) where a is the smaller gain. The support is concave in k. Bisection brackets the maximum on a grid of mesh 10⁻¹⁰. A tangent over that bracket bounds it above. With a = 0 use R = k/(1−k) directly. The output comparison uses lower spectral weights, integer square roots rounded down, and the upper endpoint of t. The mean of the two square-root sums is tested before squaring.
- adversary/math contains the reflection argument, the representation calculation with independent mixed moments, a counterexample to the higher-only shortcut, and an independent comparison across all 8,352 directed and paired row types. The additional sextet and adjoint proposals in that review were not used in the reported new numbers.
- adversary/point contains an independent expansion and an ordered histogram CSV of the earlier obstruction. adversary/dual includes a second accumulation of the old proof and the table mass checks used for the sharper residual debit. In historical review commands replace build by prior or use the corresponding relative path.

## Limits of the obstruction

The original rational point has y just below .335. It satisfies the original 51,113 inequalities and both complete 34-matrix families. It fails 50 ordered binary tests and 278 signed tests. Only 32 fail the single direction vacancy minus activity. These exact counts include ordered symmetry copies.

The vector in evidence/conditional-point.json.gz gives, after the objective-only tightening in the checker, the exact value

    y = 401999928531080705644085549 / 1199999999999999176100000000.

It passes all 12,602 equations, 55,960 linear inequalities, 34 full four-wing matrices, 34 full signed face slices, 400 full conditional matrices, and the original scalar envelopes. The four-wing and signed cube matrices remain positive definite after subtracting 10⁻¹¹ I. The 400 new matrices remain so after subtracting 10⁻¹² I. All real split supports and the directed and paired comparisons at **both vacant marks** pass for the 400 histogram pairs and 16 pairs of vacancy counts. Nonvacant comparisons in this model are finite selections.

The resulting certified bracket for this relaxation is .32173213 < inf y < .334999941. This same point fails 767 later rows. Its value gives no obstruction at that objective to the 69,454-row model. The counts in diagnosis.py address a different question. They test the full matrix at every ordered pair of parallel labels and histograms. The point fails 1,986 of 6,000 tests outside the vacant sector. Some of these matrix directions are already sampled by later rows. Adding the two failure counts would double count some evidence.

The feasibility search used sufficient matrix restrictions, projected directions and separate repairs. Exact sparse elimination restored the homogeneous equations. With all other normalized coordinates fixed, reducing the objective until inequality 12,717 becomes tight gives the fraction above. The packaged checker repeats this step, tests the original point and the tightened point against the linear model and checks every stated cone at the tightened point. The search path is unnecessary for verifying a point. The archived discovery routine is for lower bounds only.

None of these artificial points is asserted to be the Wilson distribution. A lower certificate is valid for any larger system that retains its analytic premises. The converse for feasible points requires explicit checks. The reported arithmetic does not prove or disprove the proposed full Wilson inequality.

## Using the signed diagnostics

The file checked/all-axial.csv gives all 6,400 ordered cells in exact rational form at the replacement point. The two parallel labels use 0 for vacancy, 1 for fundamental, 2 for dual and 3 for degree at least two. Histograms are in the same order. The negative minor field is zero when every principal minor passes. The indices refer to the first negative principal minor in increasing order of size and then lexicographic order. The replay regenerates the CSV and compares it byte for byte after newline normalization. The corresponding 400-cell scan of the earlier point is in adversary/point/histograms.csv.

One new failure has a vacant mark opposite a fundamental, with g = (2,0,1,0) and h = (1,0,1,1). The unnormalized quadratic form on [1,−1,−1,−1] is −917926793546304 / 11999999999999991761 on the probability scale. The original signed law already has these columns. Across the other 6,000 cells, 867 binary restrictions and 1,986 signed matrices fail, including 586 failures of this one vector.

## Limit of the last feasibility search

A separate search tried to repair the replacement point for the final system. It fixed the objective and the position, signed face and slice coordinates, and restricted changes in other coordinates. The solve reached its 340-second limit after 16 iterations. The returned vector had negative coordinates and failed equality and inequality checks. This experiment neither establishes infeasibility nor provides a new obstruction. The lower certificates are independent of it.
