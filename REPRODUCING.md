# Checking the SU(3) calculations

Run from the repository root. Use Python 3.12 on a 64-bit platform and keep assertions enabled. For the four-path check and the independent Haar comparison the tested environment uses NumPy 2.3.5. The checks are offline once the environment is installed. No solver, checkpoint or untrusted Python object is loaded.

~~~sh
python3 -m venv .venv
.venv/bin/python -m pip install numpy==2.3.5
~~~

## Pressure and volume estimates

Run the following constant checks using the standard library.

~~~sh
python3 -I -B -S pressure/curvature.py
python3 -I -B -S pressure/color_curvature.py
python3 -I -B -S pressure/check_pointwise.py
python3 -I -B -S pressure/check_envelopes.py
python3 -I -B -S pressure/check_moments.py
~~~

The [local](pressure/curvature.md) and [color](pressure/color_curvature.md) checks verify spectral estimates and integrated curvature corrections, including both the constant and varying coefficients for the color comparison. The first command includes the [spectral check](pressure/pressure.md) that uses the stated lower bound at six. CI also checks that the six-coupling replay supplies that input. The [polynomial check](pressure/pointwise.md) verifies relative errors at the two couplings by exact subdivision. The [volume check](pressure/envelopes.md) verifies upper and lower Haar integrals for the spanning-tree estimate. The [swap check](pressure/moments.md) counts the periodic and open cuts on three boxes and verifies degree bounds by rational arithmetic. These scripts do not solve the complete moment programs, compute a four-dimensional partition sum or certify differentiability of the limiting pressure.

## Coupling six, regenerated lower certificate

The [calculation at six](beta6/README.md) uses shared source code from both historical directories. Keep the repository layout intact.

~~~sh
sha256sum --quiet -c beta6/SHA256SUMS beta64/SHA256SUMS
python3 -B certificates/run_checks.py --integrity-only
python3 -I -B -S beta6/finite.py
python3 -I -B -S beta6/tail.py
.venv/bin/python -I -B beta6/run_checks.py
~~~

The first two Python programs in `beta6/` check the spectral constants over finite and unbounded heights respectively. The last rebuilds 44,720 columns and 12,602 equations with two inequality lists of sizes 69,519 and 76,270. It checks both matrix hashes and applies two integer verifiers to each. Expect `Initial certificate verified 0.47305255540046`, then `PASS at beta=6, strict lower bound 0.47341199936331` and confirmation of 0.47301626454220. The full commands take several minutes. Only the row generation needs NumPy.

To search for new prices, install SciPy in the same environment and specify a fresh output filename. This optional computation can take much longer.

~~~sh
.venv/bin/python -m pip install scipy==1.17.0
.venv/bin/python -I -B beta6/refit.py --refined new-six.zip
~~~

Omit `--refined` to search the first system instead. The search verifies its result against 0.47301626454220 before saving. Search results can depend on solver and platform. The checked-in multiplier archives fix the exact proofs used for the public results.

## Coupling 6.4

| Scope | Command | Last success line |
|---|---|---|
| File integrity | python3 -I -B -S beta64/run_checks.py --integrity-only | Integrity PASS with file count |
| Exact arithmetic on five printed inequalities | python3 -I -B -S beta64/run_checks.py --quick | Five integer pairings PASS |
| Derive the five rows and check them against the displayed coefficients | .venv/bin/python -I -B beta64/run_checks.py --short | Reconstructed tables PASS |
| [One-face moment bounds](beta64/proofs/boundary35.md) and two exclusion radii | .venv/bin/python -I -B beta64/src/boundary35.py | Moment matrices 50, 45, 20, 18 and 288 free entries PASS |
| [Simultaneous moment constraints](beta64/proofs/cone36.md) | .venv/bin/python -I -B beta64/src/cone36.py | Previous refit, even block represented and odd block excluded PASS |
| [Uniform extension for the exact exponential](beta64/proofs/exp36.md) | .venv/bin/python -I -B beta64/src/exp36.py | Exact exponential extension PASS at 65 distinct locations |
| [Two opposite faces on the same plane](beta64/proofs/opposite36.md) | .venv/bin/python -I -B beta64/src/opposite36.py | Opposite-face exclusion PASS on 131 coordinates, normalized radius 0.0000784947 |
| [Trial before the simultaneous fit and two further tests](beta64/proofs/follow35.md) | .venv/bin/python -I -B beta64/src/follow35.py | Refit trial, two separate positive matrices and one negative joint test PASS |
| [First two-face certificate](beta64/proofs/two37.md) | .venv/bin/python -I -B beta64/src/two37.py | Continuous two-face price PASS on 43 and 31 rectangles up to interchange |
| Rebuild the programs, the integer bounds and the assignment exclusions | .venv/bin/python -I -B beta64/run_checks.py | FOUR PATHS PASS |

The full replay includes the shorter tests. Allow several minutes. It checks 46,052 variables, 10,570 equalities, one normalization and 170,833 original inequalities, followed by two supporting inequalities for the full one-face program and four for the joint two-face program. The four-face proof adds 113 plane squares, a marginal price and three joint prices. The complex extension adds 356 comparisons. The example beginning with 0.50295197378002 passes the original 131,138 rows. It fails 13,351 of the next 29,663 tests and 2,526 of the 4,652 further rows. The [block extension](beta64/proofs/layer35.md) adds 5,380 more rows. It rejects this example on 648 rows and the rounded primal trial on 5,355. Expect `Verified at 32/5 full38 0.50248527210125`. The verifier reads the original direction file in [beta6](beta6/directions.zip) and recalculates the supports at $32/5$. See [the certificate guide](beta64/README.md) for the differences between the lists.

The [ordered matrix digests](beta64/src/bind33.py) include the column dictionary, the unit and objective indices, every equality, the normalization and the successive lists of inequalities. For each list, sort column indices within a row and keep the order of the rows. The replay checks all twenty-two prefix digests, accounts for every archived multiplier vector and requires both integer evaluators to reject a truncated vector and a negative inequality price.

The [exact benchmark](beta64/proofs/benchmark36.md) is checked during the full replay. Expect `Earlier LP feasible with all 170833 rows, score below 0.50248153281360 PASS`. To regenerate a rational point from the signed trial using SciPy 1.17.0, choose a new output path and run

~~~sh
.venv/bin/python -I -B beta64/recover36.py recovered-point.zip
~~~

The LP search may choose different corrections on other platforms. The integer check of the archived point is independent of that search.

Optional numerical search requires SciPy 1.17.0 in addition to NumPy. A fresh fit need not return identical multipliers. It must pass integer verification before an archive can be saved.

~~~sh
.venv/bin/python -m pip install scipy==1.17.0
.venv/bin/python -I -B beta64/refit.py --stage first new-64.zip
~~~

Use `--stage joint` for the second partial refit. The `active` search frees every positive price in the old certificate and includes the seven new tensor tests. The `follow` search uses the first certificate as a starting point and adds 5,210 adaptive tests. Use `--stage all --time-limit 1800` to release every multiplier on that 158,984-row list with the original time budget. The published run reached the time limit after 94 iterations. Only the final integer weights are needed for verification. Use `--stage minor` for the restricted search from the active prices with all 830 additional principal-minor comparisons. The `project` stage starts with the prices from `all` and performs a restricted refit including the 830 original minor tests and 987 updated comparisons. Search runtime depends on the machine. The public verifier uses the stored integer weights and needs no SciPy.

Use `--stage early` for the partial cube refit and `--stage cube` for all 165,453 rows with no fixed prices. Use the default `--stage block` for all 170,833 rows with no fixed prices. The earlier unrestricted cube search reached the limit of 125 iterations. Search precision affects the proposed multipliers. The verifier uses exact integer arithmetic on the full rows. All stages use the same two integer checks at the end. There is no need to install the solver for a replay.

### Two opposite faces

The last step of the full replay uses the [continuous square test](beta64/proofs/two37.md) and the two integer evaluations. To repeat the initial restricted price search with SciPy 1.17.0, use a fresh output path outside the data directory.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -I -B beta64/price37.py first37.zip
~~~

The [wider price](beta64/proofs/two37.md#strict-increase-after-readjustment) can be regenerated from its [saved trial](beta64/search/wider37.npz) or searched again using the stored subset of indices. The next [saved trial](beta64/search/broad37.npz) uses the last of those directions as a proposal and allows every signed equation to change price. The full offline replay requires neither SciPy nor these optional runs.

~~~sh
.venv/bin/python -I -B beta64/refine37.py restored-wider37.zip
.venv/bin/python -I -B beta64/refine37.py new-wider37.zip --search
.venv/bin/python -I -B beta64/refine37.py restored-broad37.zip --broad
.venv/bin/python -I -B beta64/refine37.py new-broad37.zip --broad --search
~~~

The second command reruns six alternating fits. The numerical solver can issue precision warnings. All proof claims use the full exact checks.

### The joint two-face measure at 6.4

The [full program](beta64/proofs/two37.md#full-joint-refit) has two optional numerical stages. The first two commands below replay the price repair or repeat its search from the [saved coupled trial](beta64/search/trial37.npz). The last two repeat the large numerical solve and refit a price using that new output. Use SciPy 1.17.0 and fresh output paths.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -I -B beta64/refit37.py restored-full37.zip
.venv/bin/python -I -B beta64/refit37.py searched-full37.zip --search
.venv/bin/python -I -B beta64/solve37.py new-trial37.npz
.venv/bin/python -I -B beta64/refit37.py new-full37.zip --trial new-trial37.npz
~~~

Pass the option --trial beta64/search/trial37.npz to solve37.py to reuse the saved directions. The numerical search took about 50 minutes and stopped at 137 iterations with an imprecise status. The arithmetic replay reads the integer certificate directly. Reruns on other machines can vary, including whether repair succeeds.

The [two-face witnesses](beta64/proofs/two37.md#measuring-the-change-in-the-minimum) are part of the offline replay. Look for these lines.

~~~text
0.50248465977416 < two-face minimum < 0.50248478340765 PASS
0.00000117189154 < gain over one face < 0.00000135756643 PASS
~~~

The first optional command below uses the [saved correction](beta64/search/correction37.npz) and regenerates both rational points and all four positive representations. The second repeats the 15-pass sparse search. The third attempts to repair a different coupled trial. The numerical routines can return warnings even when their output is sufficient for exact repair. The exact check is decisive. Only the original data files belong in the data directory.

~~~sh
.venv/bin/python -I -B beta64/restore37.py restored-point37.zip
.venv/bin/python -I -B beta64/restore37.py searched-point37.zip --search
.venv/bin/python -I -B beta64/restore37.py new-point37.zip --trial new-trial37.npz
~~~

The [three-face exclusion](beta64/proofs/third37.md) runs independently of the price calculation and uses the same two certified witnesses. It is included in the full replay and can also be checked separately using NumPy.

~~~sh
.venv/bin/python -I -B beta64/src/third37.py
~~~

### Joint one-face moment search at 6.4

The full replay checks the [two-sided result](beta64/proofs/solution36.md) with integer and rational arithmetic. Expect the following two lines before the final conditional lower bound.

~~~text
0.50248342584122 < joint minimum < 0.50248348788262 PASS
0.00000189302762 < gain in minimum < 0.00000201067964 PASS
~~~

The [saved numerical trial](beta64/search/trial36.npz) preserves all original and atomic values, all matching prices and the atom locations and directions. To regenerate the certificates from it with SciPy 1.17.0, use a fresh output path. The thread limits apply to both numerical programs in the current shell.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -I -B beta64/polish36.py beta64/search/trial36.npz restored.zip
~~~

To repeat the optional search from scratch, use

~~~sh
.venv/bin/python -I -B beta64/solve36.py trial.npz
.venv/bin/python -I -B beta64/polish36.py trial.npz joint.zip
~~~

Both programs rebuild the original 170,833-row system. The first saves the floating-point solution, prices and candidate atoms. At 128 iterations the solver took about 48 minutes on the reference machine and stopped at the iteration limit. The second program tries to construct both exact lower certificates and a joint feasible point. It writes the seven entries in the [published archive](beta64/data/moments36.zip). Variations in numerical libraries may change the solution or prevent successful repair. Keep new trial archives outside the data directory. The published replay checks the archived certificates without SciPy, a saved solver session or a numerical optimality assumption.

Two independent local calculations check finite representation modes through height 399 and the rational estimates used in the [high-mode argument](beta64/proofs/geometric.md).

~~~sh
python3 -I -B -S beta64/proofs/check28.py
python3 -I -B -S beta64/proofs/tail28.py
~~~

The manifest uses repository-relative paths. The 6.4 calculation regenerates the geometry from files already tracked in the coupling-six subtree. The coupling-dependent coefficients and objective are rebuilt at $32/5$.

## Coupling six, mixed reflection

~~~sh
python3 -I -B -S mixed6/check_tv.py
.venv/bin/python -I -B mixed6/check_haar.py
~~~

The first command checks the lower and upper certificates for a local displacement problem. Expect **Local TV audit PASS**. The second compares all 195 deleted-star supports with an independent calculation at six. It also identifies 179 vacuum coefficients that would be too small if copied unchanged to 6.4. [Scope of the local result](mixed6/README.md).

## Coupling six, original lower certificate

The [research note](certificates/Lunars-SU3-Shared-Outputs.pdf) states the physical assumptions and the two distinct uses of the arithmetic. All paths below start at the repository root.

### Minimum replay

Use Python 3.11 or newer with assertions on. Linux and Python 3.12 are the reference environment. The proof checker has no numerical solver dependency. Its main tasks are generating integer rows, summing the certified multipliers, and verifying rational feasible points. The extended checks use the Unix resource module and a writable temporary directory.

~~~sh
python3 -B certificates/run_checks.py --integrity-only
python3 -B certificates/run_checks.py
~~~

Expect a digest verification, five lines beginning with `Best certified y, u, share`, and a final `PASS`. On the fifth round the first two numbers begin with 0.32456816706871 and 0.47236974610408. The final point is called `fine5`. Its objective after tightening is

$$
\frac{8320900249275335228634775709}{23999999999999989165000000000}.
$$

This rational value belongs to the last relaxation. It need not be attainable by any Wilson measure.

### Check different parts separately

| Question | Command or document |
|---|---|
| What does the finite-volume argument require? | [Geometry, orientations and transfer operator](certificates/review/analytic/review.md) |
| Why can an output be charged only once? | [Orthogonality argument](certificates/review/analytic/simultaneous.md) |
| How is each stage built? | [Technical file guide](certificates/README.md) |
| Does the final point survive both matrix families and the directed allocation? | `python3 -B certificates/signed_budget.py` |
| Can the multipliers and row expansions be reconstructed separately? | `python3 -B certificates/review/dual/later.py certificates certificates/conditional certificates/evidence 5` |
| How are the earlier matrix failures counted? | [Census derivation](certificates/review/point/review.md) and [ordered raw minors](certificates/review/point/minors.csv) |
| How do I repeat the earlier checks too? | `python3 -B certificates/run_checks.py --independent --history` |

The GitHub Actions workflow runs the main verification on pushes to main and pull requests. Selecting **Run workflow** adds the extended review and history checks. The earlier archive also has its own [replay options](certificates/conditional/prior/README.md). The most expensive optional numerical searches are separate from verification.

### How to interpret the original evidence

1. **Lower bound.** Every stored direction represents a necessary inequality. The proof uses integer multipliers for a finite subset, bounds the entire residual using the marginal equations and probability budgets, and converts the result to a plaquette bound with outward spectral bounds. No optimal LP status is needed.
2. **Counterexample to sufficiency.** The final feasible vector passes all 87,929 stored linear tests and every complete matrix family specified in the note, including all 6,400 four-label and 784 seven-label conditional matrices. It also passes 112 extra signed comparisons. The rational allocation covers the directed family of page 9 at a common support parameter across classes for each input. A physical interpretation still requires the analytic premises.
3. **Failure counts.** The 1,986 failures refer to an older point on the 55,960-row model. They count ordered matrix events, not symmetry classes. The old point was feasible for the model in which it was introduced. The expanded constraints reject it.
4. **Scope of cross-checks.** The separate reconstruction shares parts of the model generator. It checks new rows, signs, weights and residual estimates independently of the optimizer. Its last round was added after the initial AI reviews. The two-class and signed allocation checks are arithmetic checks. The final page 9 argument still merits independent human review.

### Original certificate contents

The certificate subtree includes the original verification code, compressed evidence, selected discovery logs and earlier mathematical notes. Historical notes retain their original dates and review labels, including earlier claims superseded by later tests. Some numerical transcripts include unsuccessful attempts. Only the exact checks support the displayed bounds.

The public copy removes local scratch paths from four diagnostic logs and updates the current note's front matter, AI attribution and verification instructions. Affected manifests were recomputed. The mathematical checker sources, ordered tables, rational witnesses and dual data are unchanged. The nested Star ZIP is retained for its original source checks. The top-level manifest in the certificate subtree covers the proof package, including nested manifests. Line endings inside that subtree must be preserved.

The note was built with XeLaTeX from [shared.tex](certificates/shared.tex). Its fonts are listed in [preamble.tex](certificates/preamble.tex). For rebuilding, run XeLaTeX twice on a copy of the TeX sources in a separate directory.

## Reporting a discrepancy

Use the first failing line or the smallest explicit counterexample you can find. Include the short commit ID from `git rev-parse --short HEAD`, the interpreter version, and the command you ran. For analytic objections, identify the lattice size, orientation, insertion sign or conditioning event where the reasoning fails.

## Four fixed faces at one link

The [four-face calculation](beta64/proofs/plane38.md) has a stand-alone exact exclusion test, also included in the full replay. The second command independently checks the numerical projection of every candidate column and both parity blocks against the two-face marginal. The final command runs the optional simultaneous search with SciPy 1.17.0 and requires a new output path.

~~~sh
.venv/bin/python -I -B beta64/src/plane38.py
.venv/bin/python -I -B beta64/solve38.py --check-map
.venv/bin/python -I -B -u beta64/solve38.py trial-local38.npz
~~~

The search can take hours. Its finite dictionary and numerical tolerances require separate checks before drawing conclusions about the continuous problem.


The full replay includes the [marginal price](beta64/data/early38.zip) and the joint prices on [three intervals](beta64/data/net38.zip) and [six intervals](beta64/data/fine38.zip), followed by the [price from the full trial](beta64/data/full38.zip). Expect the following lines.

~~~text
Continuous four-face price PASS on 18145 control tuples in both sectors
Full four-face gain over two-face minimum exceeds 0.00000048869360 PASS
Verified at 32/5 full38 0.50248527210125
~~~

To repeat the conversion of the saved price proposals to integer certificates with SciPy 1.17.0 use fresh file names and one BLAS thread. Add the --search option to repeat each numerical price search. New floating-point proposals can differ. The exact checks remain necessary.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -I -B beta64/price38.py early-local38.zip
.venv/bin/python -I -B beta64/net38.py net-local38.zip
.venv/bin/python -I -B beta64/net38.py --fine fine-local38.zip
.venv/bin/python -I -B beta64/net38.py --full full-local38.zip
~~~


The [four-face feasibility certificate](beta64/proofs/plane38.md#measuring-the-increase-after-readjustment) is also part of the full replay. It works directly from the integer data, without a numerical solver.

~~~text
Shared four-face point and 666 matrix masses PASS
0.50248527210125 < four-face minimum < 0.50248701648371 PASS
0.00000048869360 < gain over two faces < 0.00000235670955 PASS
~~~

To generate a feasible-point certificate from the saved numerical trial, support and free-coordinate correction, run the following command with the same single-thread settings. The optional --search flag repeats the comparison search and may take much longer. The exact checks decide whether a new proposal works.

~~~sh
.venv/bin/python -I -B beta64/restore38.py point-local38.zip
~~~

The [complex-trace test](beta64/proofs/phase38.md) uses the same four-face point. It runs separately from the optimization and is included in the full replay. To check it alone with NumPy, run

~~~sh
.venv/bin/python -I -B beta64/src/phase38.py
~~~

The last line should read “Imaginary trace test excludes the four-face point PASS”.

## Complex data on all four faces

The [joint complex-trace certificate](beta64/proofs/trace39.md) runs as part of the full replay. The first command below checks just the product table, symmetries and price directions. The second rebuilds the full system and verifies the multipliers.

~~~sh
.venv/bin/python -I -B beta64/src/trace39.py
.venv/bin/python -I -B beta64/run_checks.py
~~~

The full replay should include

~~~text
Complex four-face gain over real minimum exceeds 0.00000093276816 PASS
Complex four-face gain over real minimum exceeds 0.00000132057419 PASS
Complex four-face gain over real minimum exceeds 0.00000139201631 PASS
Refitted complex minimum gain exceeds 0.00000505765900 PASS
Refitted complex minimum gain exceeds 0.00000566267902 PASS
All complex products matched with 2206 orbit masses PASS
Projected ceiling for 23 earlier budgets below 0.50251161630032 PASS
firstcap39 all lattice constraints PASS, score below 0.50902973517624
ceiling39 all lattice constraints PASS, score below 0.50902972316420
blend39 all lattice constraints PASS, score below 0.50837545249615
refit39 all lattice constraints PASS, score below 0.50624328543094
common40 all lattice constraints PASS, score below 0.50592835740307
join40 all lattice constraints PASS, score below 0.50591444607795
0.50249267916273 < local overlap minimum < 0.50591444607795 PASS
0.50249267916273 < complex four-face minimum < 0.50624328543094 PASS
PASS at beta=6.4, strict lower bound 0.50249267916273
~~~

To reconstruct the prices separately with SciPy, the saved numerical weights and the same single-thread settings, use new output paths. Adding --search refits the recorded inequalities. Numerical proposals still require integer verification.

~~~sh
.venv/bin/python -I -B beta64/price39.py first-local39.zip --first
.venv/bin/python -I -B beta64/price39.py second-local39.zip
.venv/bin/python -I -B beta64/price39.py boundary-local39.zip --edge
~~~

The first command below verifies the positive matrices and simultaneous repair of all [projected moments](beta64/proofs/projection39.md). The full replay also checks the retained inequalities. The second command checks the numerical moment map, including both axial sectors, against the previous real projection and phase example. Supplying a new output path to that command launches the optional numerical search. Its convergence depends on the numerical environment.

~~~sh
.venv/bin/python -I -B beta64/src/tensor39.py
.venv/bin/python -I -B beta64/complex39.py
~~~

## Overlapping planes on 19 links

The [overlap proof](beta64/proofs/overlap40.md) checks a common event in each earlier representative, two new joint laws, and the fourth trace moment after deleting the six weights. Run the first command for the distribution checks alone. Run the second for the full verification, including the corrected lattice assignments.

~~~sh
.venv/bin/python -I -B beta64/src/overlap40.py
.venv/bin/python -I -B beta64/run_checks.py
~~~

Expect `All 65890 masses and 2206 conditional factorizations PASS` twice. The [first archive](beta64/data/common40.zip) preserves the previous vertex vector. The [second](beta64/data/join40.zip) uses new vertex data. The two archives include the exact changes to the lattice coordinates. NumPy proposes inverse factors and the acceptance inequalities use integer arithmetic.

The optional numerical fit below also requires SciPy. It starts from the first law and refits all six slots at the second vertex vector. It tests numerical scalar and semidefinite feasibility. Use the exact replay above for the complete positivity and arithmetic certificates.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .venv/bin/python -I -B beta64/fit40.py
~~~

## Full joint complex witnesses

Run the first command to check just the four common matrix measures against their exact lattice coordinates. Run the second to rebuild and check all lattice rows, objective values and both sides of the [full bracket](beta64/proofs/ceiling39.md).

~~~sh
.venv/bin/python -I -B beta64/src/feasible39.py
.venv/bin/python -I -B beta64/run_checks.py
~~~

The optional numerical search below uses SciPy, single-thread settings, several gigabytes of memory and new output paths. The first pass starts with the previous real witness. The next two passes refine the same joint system. The last command attempts a new rational recovery. The last command uses the stored numerical proposal. Substitute local-stage2.npz to try recovery on the new trial.

~~~sh
.venv/bin/python -I -B beta64/jointfit39.py local-stage0.npz
.venv/bin/python -I -B beta64/jointfit39.py local-stage1.npz --stage 1 --start local-stage0.npz
.venv/bin/python -I -B beta64/jointfit39.py local-stage2.npz --stage 2 --start local-stage1.npz
.venv/bin/python -I -B beta64/finish39.py beta64/search/ceiling39.npz local-ceiling39.zip
~~~

The search can vary with the numerical libraries. The proof uses the saved integer archives directly and needs no optimizer. The projection-only example and the four full witnesses are different assignments.

To repeat the optional fit of the one-tenth mixture, use a new output path. The full verifier forms the rational assignment from the two earlier files and checks the new matrix archive without rerunning the fit.

~~~sh
.venv/bin/python -I -B beta64/blend39.py local-blend39.zip
~~~

The further refit used stages 3, 4 and 5 with 2,101, 1,801 and 2,501 steps and charge caps of 0.403, 0.423 and 0.423. It mixed a provisional correction with an earlier point as described in the [proof](beta64/proofs/ceiling39.md#further-simultaneous-refit). To repeat the last recovery on the saved proposal use

~~~sh
.venv/bin/python -I -B beta64/finish39.py beta64/search/refit39.npz local-refit39.zip --tag refit39
~~~

## Lattice refit and final complex prices

The two [refitted certificates](beta64/proofs/trace39.md#repricing-after-a-joint-lattice-fit) are verified in the main replay. These separate commands check the 1,028-entry proposal map and reconstruct the last two prices using the stored numerical trial and weights. Use new output files.

~~~sh
.venv/bin/python -I -B beta64/solve39.py --check-map
.venv/bin/python -I -B beta64/price39.py local-lattice39.zip --full
.venv/bin/python -I -B beta64/price39.py local-fine39.zip --fine
~~~

The optional linear search below can take several hours on one CPU. It is separate from the 5,868-entry joint feasibility search. The fitting code discards the support multipliers before making a continuous lower certificate.

~~~sh
.venv/bin/python -I -B beta64/solve39.py local-trial39.npz
~~~
