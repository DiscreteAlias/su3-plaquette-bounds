# A common law on a shared square

Internal Lunars research note, 24 December 2026. The lattice is periodic, four-dimensional and hypercubic with even side at least four. This calculation is at Wilson β = 6. Read Lunars-SU3-Signed.pdf first. The local variable y measures the plaquette gain in units of t′/t.

## Reproduce the results

Extract into a fresh directory and run with Python 3.10 or later, with assertions enabled. The exact checks use the standard library. The recorded run used Python 3.12.

~~~sh
python3 -B check.py
~~~

Use the following command for the new tests only.

~~~sh
python3 -B check.py --new-only
~~~

The full command verifies the bundled previous chain, three fresh independent reviews, six separations of the old stronger point, periodic geometry, the finite primal and dual, the common probability law and negative controls. The manifest covers the bundle except itself. The reproducibility log was captured before the outer manifest was written. Run times and manifest messages can differ.

## Scope of the claim

The corrected Adjacent proof survived the new reviews at its stated scope. Its strong assignment at y ≈ 0.401982896953 passes the old finite inequalities, 305 matrix instances and 422 radical comparisons. There is one exact repeat in the matrix list. The five-coordinate sign imbalance on page 3 already excludes a common extension of that assignment. No new Wilson inequality is needed for this separation.

All 31,358 old linear inequalities are retained in the new finite model. Its 39,934 coordinates obey 11,442 homogeneous equations, normalization, nonnegativity and 43,620 inequalities. A rigorously checked dual yields y > 0.31551384 and hence u_L(6) > 0.47097943 under the analytic hypotheses in the note. The floor covers over 77.006% of the requested correction. The goal y > 72t⁶ ≈ 0.409721282009 remains open.

The point in results/point.json places the minimum of this finite program below 0.31559. It uses one nonnegative law at the stated resolution. The four shared links have seven labels, the six parallel exterior links have four labels with two fundamental signs, and the twelve other exterior legs have occupancy bits. The five tables permit a simultaneous coupling by disintegration. This alone does not require a full labeled lattice extension. The vertex, cube and class-count distributions obey their listed marginals. The new witness fails additional untested matrix directions. It has no physical upper-bound interpretation.

### Final round

For every violated 2 by 2 principal minor with entries a, b, c, the vector (b, −a) gives a negative form a(ac − b²). We generated all 1,066 integer directions, divided out common factors and reran the linear program. The 1,013 distinct additional rows give 44,633 inequalities. The final certificate has 25,685 nonzero multipliers, gives y > 0.31551656 and u_L(6) > 0.47097985, and covers over 77.007% of the correction. This is a second lower certificate. The earlier point fails these new rows. No upper certificate is claimed for the last round.

Run python3 -B src/minors.py extra.json to export the additional directions in the same format as the original list. The file name must be new. They are regenerated directly in src/expanded.py, which also verifies that every earlier constraint remains present. This round adds one direction per detected violation. Full 2 by 2 positivity and the larger semidefinite cones remain untested in other directions.

## Contents

| Path | Purpose |
| --- | --- |
| adjacent/ | Prior release, including Joint and its earlier Star source chain. Its PDF has the same extracted text as the supplied copy. |
| fresh_geometry/ | Independent incidence and vertex reconstruction, periodic counterchecks and the higher-turn separation. |
| fresh_operator/ | Independent reflection, color and filter review with exact Weyl coefficient bounds. |
| fresh_witness/ | Independent old assignment and dual arithmetic, rotation and signed spectator separations. |
| src/reject.py | Direct five-coordinate comparison, separate Farkas certificate, two-count reflection and odd vertex comparison. |
| src/law.py | Uncompressed incidence sums and column orbits for X, J, R, Y (called seven), and U. |
| src/strength.py and src/strengthen2.py | Position moments, exterior conditions, new channel and filter tests. |
| src/vertex_gram.py | Site reflection matrices using outward link labels, with fixed-plane vacancies. |
| src/cuts.py | Regenerates matrix and channel inequalities from integer directions. |
| src/periodic.py | Embeds labeled cycles, averages all sites, signed frames and both conjugates, then checks 10,753 incidence equations and turn bounds. |
| src/glue.py | Expands all ordered events by a separate enumeration of symmetry images and verifies every interface of the coupling. |
| src/certify.py | Checks the exact primal, the dual by two residual calculations, omitted minors, and deliberate corruptions. |
| results/ | Extra integer test directions, residual-charged dual, integer primal and the second extension certificate. |
| src/minors.py and src/expanded.py | Derive all 1,066 further directions and check the separate final dual in results/sweep.json. |
| src/search.py | Optional numerical discovery and repair, separate from verification. |

## Reading the certificates

Each array in directions.json has a type, a zero-based generator index and an integer vector. M and O select new and inherited Gram forms, V selects a site vertex form, and Q and P select new and inherited channel comparisons with positive weights. The 9,940 proposed directions include repeats after symmetry and row reduction. The code reconstructs all coefficients and counts each new normalized row once within each family. Inherited rows retain their original order.

Each coordinate of point.json is a numerator over the total square mass. The dual contains a denominator, a normalization numerator and a dictionary of row multipliers. Indices start at zero, with all equations first. Only homogeneous equations admit negative multipliers. The residual charge is computed again on the full program with integer arithmetic. The raw objective returned by a numerical optimizer is never used as a bound.

## Numerical work and its limitations

Discovery used SciPy with HiGHS. Trial solves kept subsets of inherited rows and restored violated rows. The final dual indices were transferred back to the complete list. Some optimizer runs had imprecise status or unusable restored coordinates. Candidate multipliers are only a source of integers. A positive residual cost is deducted explicitly. The final point uses an interior search, a sparse least-squares correction and exact integer elimination. Every checked inequality and equality is evaluated again with integer numerators.

The optional script uses NumPy and SciPy including SciPy's private HiGHS interface. It reads the saved direction list. Running it on another version can return different candidates. A candidate is useful only after the rational checks. The commands below create new scratch directories and leave the release untouched.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B src/search.py trial_point --cap .31559
OPENBLAS_NUM_THREADS=1 python3 -B src/search.py trial_more --additional
~~~

The second command proposes further directions from the supplied witness. No complete semidefinite optimization, claim of priority, or formal verification of the transfer and reflection arguments is asserted.
