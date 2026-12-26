# Adjacent marked links in the Wilson SU(3) cut

Internal Lunars research note, 24 December 2026. Start with Lunars-SU3-Adjacent.pdf. The problem concerns the periodic four-dimensional Wilson lattice at β = 6, even side at least four. This archive contains the full earlier Joint checks and their Star source chain as well as the new adjacencies, algebra and three independent audits.

## Replay

Extract into an empty directory. Run from the top level using Python 3.10 or later without optimization flags. The arithmetic needs only the standard library. The recorded replay used Python 3.12.

```sh
python3 -B check.py
```

For the corrected geometry, finite dual and both feasible points only, run the following.

```sh
python3 -B check.py --adjacent-only
```

The manifest checks file integrity. The complete earlier Star arithmetic replay is recorded in joint/source/star-replay.txt and can be repeated separately from the enclosed Star archive. The main command validates that archive's hashes and reruns the previous Joint checks. The proof of operator inclusion on a Wilson lattice requires mathematical review. The feasible points below the target have no claimed Wilson realization.

## What changed

- The earlier point at 0.314 passes the actual earlier finite inequalities, all 196 conditional leg matrices and its five auxiliary binary matrices. The separate audits also give five direct obstructions to extending it. In particular a reflection through the legs rejects the square masses alone.
- Swapping the mark from the starting x edge to the starting y edge acts on the ordered square bits by (m,C,A,B) → (B,A,C,m). The transverse occupancy count at the origin stays fixed. The initial implementation swapped the last two bits. Its reported interim lower bounds are withdrawn. The final dual and both points use the corrected equations. Some test vectors found during exploration were retained. Each is checked afresh as an arbitrary integer direction in a valid matrix or a positive list of weights in a channel inequality. No exploratory optimum is used as input.
- The stronger point satisfies the same finite rows as the near-minimizer, plus all 305 matrix conditions and 422 unlinearized channel inequalities at the displayed resolutions. This proves a limitation of these tests even with every direction imposed. The upper matrices have relaxed diagonal blocks. They need not be actual joint reflection matrices.
- The next experiment is to keep both sides of the square in a single signed law, including the two leg patterns and the three parallel neighbors at each center. The actual joint matrix must then have all the given projections simultaneously. First test whether the strong point admits this completion.

## Certified intervals

The finite linear minimum lies strictly between 0.31442634 and 0.31443952. Under the analytic comparisons this gives a plaquette mean above 0.47081245. The requested threshold is 0.485445154978… . The stronger point lies strictly between 0.401982896953 and 0.401982896954 in the normalized variable. It is distinct from the feasible point that gives the upper endpoint of the finite linear minimum.

## Files and conventions

| File | Purpose |
|---|---|
| Adjacent.tex | Source of the research note. The PDF uses XeLaTeX with Liberation Serif, IBM Plex Sans, DM Mono and Latin Modern Math. |
| joint/ | Prior note and intact Joint checks, including its Star inputs. Imported arithmetic sources are compared byte for byte. |
| wing_audit/ | Independent transverse-site test and evaluation of the earlier four-wing polynomial. |
| seam_audit/ | Proofs and exact tests at fixed square coordinates and fixed signed histogram coordinates. |
| obstruction_audit/ | Independent old coordinate reconstruction, rational LDL factorization, binary extensions, Gauss and channel checks. |
| src/extend.py | Builds on model.py. Adds the wing, vertex, cube, signed histogram and adjacent-edge laws with their constraints. |
| src/geometry.py | Counts two periodic configurations averaged over 48 signed frames and both charge orientations. It checks incidence only. |
| src/gram.py | Constructs the ten matrix families from the variables. All selected tests use explicit integer vectors. |
| src/channels.py | Recomputes the channel coefficients, tensor products and positive weights with outward rounding. |
| src/verify.py | Checks the near-minimum point and exact dual, including four deliberately bad inputs. |
| src/full.py | Checks the stronger point, leading minors, arrow matrix Schur complements and lower enclosures of square roots. |
| results/bgcshrpwf/ | Contains dual.json, point.json and strong.json in the row order emitted by the source. |
| replay.txt | Console record from arithmetic verification. |

The μ coordinates use the order (mark, opposite, far leg, starting leg, vacant spectator count). Codes 0 to 6 mean the vacuum, 3, its dual, 6, its dual, 8 and all labels of degree at least three. Each representation is oriented along the square cycle. A coordinate indexed by its orbit representative stores one event value for μ, the signed counts with legs, the paired marks and the position-resolved shared law. The wing, vertex and cube coordinates store whole orbit masses. Empty and occupied bits are 0 and 1.

The file stem bgcshrpwf enables all nine sets of extensions. There are 4,926 stored integer directions in bgcshrpwf.json and 1,111 weighted channel tests in bgcshrpwf-channels.json. The matrices and coefficients are rebuilt from their definitions. The verifier never loads floating point estimates of the optimum.

## Optional numerical search

The discovery scripts use NumPy, SciPy and the HiGHS interface shipped with SciPy. Use a separate copy of the archive for discovery because it writes output files. The solver is unnecessary for verification. From src, the following commands regenerate numerical candidates using the fixed test lists.

```sh
export OPENBLAS_NUM_THREADS=1
python3 -B linear.py bgcshrpwf 1
python3 -B interior.py bgcshrpwf .33 8e-10 2000 1
python3 -B verify.py
```

The solver output may depend on versions. The exact certificates shipped here remain the reference. The interior search uses strictly positive margins, then repair2.py eliminates the homogeneous equations over integers. The final feasible coordinates are divided by their square mass. eig.py and refine.py select violated directions or weights. The stronger point came from a zero-objective interior solve with a 0.402 cap, followed by exact repair. It is checked against the entire final list independently of its discovery run.
