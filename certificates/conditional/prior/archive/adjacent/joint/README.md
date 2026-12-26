# Lunars · SU(3) weighted path and four-square optimization

Internal research record, 24 December 2026. Read Lunars-SU3-Joint.pdf first. This archive also contains the earlier weighted-path note and the intact Star archive. No external services are needed.

The setting is the four-dimensional periodic Wilson lattice at coupling 6 with even side at least 4. The full target remains open. The new lower certificate uses the analytic transfer and reflection arguments in the notes. The rational computations verify the stated finite optimization and scalar bounds. The matrices and distributions used as obstructions have no claimed realization as Wilson gauge fields.

## Replay

Extract the archive and run the following from its root. Python 3.12 was used, with just the standard library for verification.

```sh
sha256sum --check SHA256SUMS
python3 -B check.py
```

The main replay validates all 50 entries in the nested Star archive, checks agreement of the imported Star sources, and runs the new checks. The recorded output is in replay.txt. To rerun the entire earlier research chain separately, extract source/Lunars-SU3-Star-Checks.zip into its own directory and run its check.py from there. The earlier run is recorded in source/star-replay.txt. Its internal assertions require ordinary Python without optimization flags.

## Results and limits

| Check | What is established |
|---|---|
| su3_path.py and weyl.py | Direct tensor walk with 27,508,200 original triples, then independent Weyl determinants with dominance bounds and two improvements. |
| mixed.py and exclude.py | A spatial label law below target passes the indicated vacant-input tests. Two occupied fundamental inputs each reject it. |
| constants.py | Exact outward bounds on scalar coefficients, the directed sign tests and the high-degree remainder used in the linear program. |
| ablation.py | On the same reduced Star model, a lower certificate without the path inequalities and a feasible point with them place their possible gain below 0.00000239 in y. |
| verify.py | The joint finite minimum is strictly between 0.30821998 and 0.30823531. The dual uses no direct path multipliers. Its plaquette floor is above 0.46985945 under the proposed operator inequalities. |
| positive.py and binary.py | A point near 0.311 passes all 196 conditional leg matrices but fails the four-wing product at n = 3 and s = −3/4. The replacement near 0.314 passes all linear rows and all 196 matrices. Its separate binary extension has five positive definite 16 by 16 matrices. |
| controls.py | Rejects a signed mass, perturbed coordinate, negative inequality multiplier, empty multiplier list and indefinite test matrix. |

The computed upper endpoint bounds the minimum of the particular finite linear program only. The two stronger positive-definiteness checks use separate assignments. Neither upper endpoint is a bound on the physical Wilson plaquette.

## Reconstructing the program

The function emit in model.py returns a map from labels to indices, homogeneous equalities, inequalities in nonnegative form, the scaled objective, the normalization and the inequality names. The 3,457 variables include probabilities for oriented squares, count laws, opposite-label histograms and auxiliary variables. All four earlier marginal values are free. The seven codes are 0, 3, conjugate 3, 6, conjugate 6, 8 and degree at least three. A five-entry key has the order (marked, opposite, first leg, other leg, number of other vacant opposites). Each key uses a canonical representative under leg exchange and simultaneous duality. Four-wing types are numbered from zero in the code and from one in the paper.

The row definitions in star are byte copies from the supplied archive. The new rows import all distinct parameter choices from the Star anchor list and the final point witness, then add fixed rational choices from extra.txt. The integer directions in forms.txt have the order marked, opposite, k, then seven vector entries. The 712 product rows added last have the name product. Deleting just that family recovers the model used to check prior-positive.json.

Each probability witness is a list of integers divided by its total square mass. The dual file contains a denominator, a normalization coefficient and signed integer multipliers indexed into the concatenation of equalities and inequalities. The inequality multipliers must be nonnegative. The verifier pays a rigorous upper bound on the positive residual in each bounded coordinate. The reduced-model files in isolate use a different row list. Decimal displays are for readability. All acceptance comparisons are rational.

## Optional search

These scripts are for finding new candidates. Work on a copy because search may overwrite witness files or append directions. The run used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 with one OpenBLAS thread. Numerical solutions can differ between installations. The saved certificates do not depend on matching the discovery run.

```sh
export OPENBLAS_NUM_THREADS=1
python3 -B build.py d
python3 -B build.py p 9e-10
python3 -B ablation.py build
python3 -B psd.py
```

The first two commands search for a dual and a strictly feasible point, then restore homogeneous equalities over the rationals. The last command searches for the stronger witness by separating negative eigenvectors and averaging candidate solutions. It may emit a SciPy warning about passing a crossover option to HiGHS. The proof uses integer leading principal minors. The optional cuts.py and separate.py scripts explore additional Star parameters and directions in the conditional leg matrices. Changing those lists changes the program and invalidates the row numbers of the supplied certificates.

## Next experiment

Require one joint distribution for the four signed opposite labels and both sets of legs. Match restrictions on the same links across adjacent marks. Start with the replacement witness in positive.json. The present count and binary projections leave these compatibility conditions open. Keep the finite-volume reflection across the marked direction. No diagonal reflection or independence of the four physical wings is assumed in the lower certificate.
