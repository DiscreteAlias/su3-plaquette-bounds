# All conditional reflections and shared outputs at coupling six

Research record, 26 December 2026. Read Lunars-SU3-Shared-Outputs.pdf first. Files under conditional/ preserve the previous research package with local paths removed from diagnostic logs and checksums refreshed. The five rounds here start at its 69,454-row proof. The earlier replacement point tested independently here belongs to its 55,960-row model.

**Lower certificate.** For the normalized Wilson plaquette in four dimensions with gauge group SU(3), isotropic coupling six, probability Haar measure, one factor per unoriented plaquette and even periodic hypercube of side at least four, the proof gives y > 0.32456816706871 and u_L(6) > 0.47236974610408. The desired y ≥ 72 t⁶ = 0.40972128200857… remains open. The results are conditional on the mathematical transfer, group representation, reflection and existing marginal arguments. No physical counterexample or exact optimality claim follows.

**Upper witness for the relaxation.** The last point has y = 8320900249275335228634775709 / 23999999999999989165000000000. It passes both full conditional matrix families, all 87,929 recorded linear tests and the additional directed family specified on page 9. Only the earlier individual comparisons are continuous in the paired sign channel. Simultaneous price tests with a common amplitude for opposite signs and a stronger paired gain need a separate check. The case of independently varying support parameters R_i by class is also outside this result.

## Reproduce with exact arithmetic

Unpack the archive. Use Python 3.11 or later with assertions enabled in the directory containing this file. The primary and secondary verification commands use the standard library. The secondary resource reporting uses a Unix-like operating system. No network or optimizer is required. Allow a few minutes and about 2 GB of available memory for a serial replay.

~~~sh
python3 -B run_checks.py
python3 -B run_checks.py --independent
python3 -B run_checks.py --history
~~~

Each command checks the manifest first. The default reconstructs the five certificates and tests their points. The second additionally repeats the analytic consistency checks, the ordered census and the second dual verification. The final command also runs the preceding package. Use --integrity-only for file hashes alone. Earlier archives have their own nested manifests, proof notes and replays. Check the earlier package separately for additional historical tests.

The default command combines the procedures logged in checked/strict.log and checked/full-signed.log. To verify just the final point after reconstructing all rows, run the following.

~~~sh
python3 -B signed_budget.py
~~~

The arithmetic uses denominators, integer row combinations, one-sided spectral enclosures and integer square roots. The negative floating-point slacks in the lower-search transcripts do not enter the certificate. A missing basis or unknown numerical postsolve status does not settle the LP. Every lower certificate is an independent inequality assembled from the stored rows with a rigorous allowance for the residual.

## Models and tests

| Round | Inequalities | Selected | Lower y, truncated | Feasible points |
|---|---:|---:|---:|---|
| 1 | 73,659 | 17,490 | .32305227109581 | safe |
| 2 | 75,881 | 18,742 | .32316519745896 | better |
| 3 | 79,354 | 19,912 | .32368008759884 | full3 |
| 4 | 83,207 | 20,952 | .32402504436597 | alternate, close4 |
| 5 | 87,929 | 23,584 | .32456816706871 | standard5, upper5, fine5 |

Every lower search keeps all marginal variables free. Linear outer approximations include integer directions from every four-label matrix class. Round 5 also selects directions from every seven-label class. All 1,676 four-label and 246 seven-label classes have positive multipliers in the final dual when earlier directions are included. The narrower count labelled conditional6400 excludes inherited directions. The full matrix constraints are imposed directly in the numerical feasibility search and checked exactly at the witnesses. No claim is made that any finite cut list alone is equivalent to the full cones.

- safe is checked against all round 1 rows, legacy scalar tests, the two original 34-matrix families and every four-label matrix. From better onward the test also includes 10,016 earlier continuous comparisons. All three round 5 points additionally pass all 784 seven-label matrices.
- better separates the two-input inequality on 11 exteriors. It is evidence against deriving the target using the round 2 constraints alone.
- close4 and upper5 use allocations for the two-class directed demand over all real output prices and amplitudes. close4 fails 759 seven-label matrices. upper5 fails the additional 112 signed inequalities in the probe.
- fine5 survives all these tests. It uses rational upper supports for the entire directed gain formula of page 6, together with the earlier two-class formula. It has 4,176 allocations with 12,304 terms on 7,184 output budgets. For the signed formula, R is common across classes separately for each ordered input and exterior. The three final points lie on the same side of the physical target. They concern possible marginal data in the relaxation only.

## Audit trail

- review/analytic contains the reconstruction from the finite lattice integral, the representation bounds, both reflections, cap counting, extensions and the proof of orthogonality at a shared output.
- review/point gives an independent ordered expansion, the determinant table and a test of the earlier continuous formulas. The 1,986 failures are ordered blocks, representing 518 symmetry classes. The supplied minors.csv contains raw integer minors before division by the appropriate power of the mass.
- review/dual reconstructs the earlier certificate, signed spectral estimates and probability budgets. The fresh reviewer examined the first four rounds of shared-output work. The level in later.py was extended from four to five for a second reconstruction of the fifth certificate. The verifier reuses inherited model generators and checks the newly appended rows separately. The final continuous budget argument on page 9 was developed afterwards. It has a mathematical derivation and exact arithmetic checks, without a separate agent sign-off.
- checked/review.log, later.log and later5.log are the additional replays. The short direction counters in those logs omit inherited rows. The inclusive counts appear in checked/full-signed.log. Numeric logs record the searches. Earlier review commands that mention working directories can be replaced by run_checks.py --independent.
- evidence/d1.gz through d5.gz contain compressed JSON with row descriptors, selected inequality indices and the denominator, normalization multiplier and sparse integer multiplier map. Each map indexes equations first, then inequalities. Rounds 1 and 2 share a cumulative prefix. Round 3 starts a second sequence following all round 2 rows. Round 4 adds the 400 two-input rows at its end, before the round 5 additions. The evidence files named for feasible points contain raw integer masses. tighten changes only the objective and clears denominators before verification.
- proof.py, family.py and positive.py perform the main reconstruction. charge.py and simple.py construct the finite comparisons. sevenforms.py checks the seven-label census and full matrices. last.py and fifth.py record exact values. probe.py reconstructs the 112 additional tests. allocate.py, signed_budget.py and majorant.py verify the continuous budget bounds and simultaneous price checks.
- The continuous certificate uses the scale 10²⁴ for shares. For each input the second array of fine5full.gz stores k, then the list of u_i, then the list of v_i in the notation on page 9, all at scale 10¹⁷. Each demand is bounded above before comparison with downward-rounded resources. The estimate is conservative for proving feasibility.

## Optional numerical work

The optional scripts use NumPy and SciPy 1.17, including the version-specific HiGHS interface for LP discovery. A solver result is a proposed direction for checking. Only a successful exact replay establishes a claim.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B optimize.py --stage 5
OPENBLAS_NUM_THREADS=1 python3 -B search.py
OPENBLAS_NUM_THREADS=1 python3 -B find_budget.py
~~~

The first command repeats the selected free-marginal linear search. Add --all-rows to solve all generated linear rows at once. The second runs the scaled projection search with all matrix cones, starting from standard5 by default. It checks a repaired integer result. Use --start close4 to try a point from the previous round. The option --allocate also seeks two-class output shares and may require more epochs. The final command regenerates the signed allocation numerically on the recorded fine5 point and checks it exactly. Candidate selection and floating-point iterates can vary by machine. Replay of the saved evidence requires none of these scripts.

The TeX sources compile with XeLaTeX and the fonts specified in preamble.tex. The PDF is included.
