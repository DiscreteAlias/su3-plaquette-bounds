# Checking the SU(3) calculation

The [research note](certificates/Lunars-SU3-Shared-Outputs.pdf) states the physical assumptions and the two distinct uses of the arithmetic. All paths below start at the repository root.

## Minimum replay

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

## Check different parts separately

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

## How to interpret the evidence

1. **Lower bound.** Every stored direction represents a necessary inequality. The proof uses integer multipliers for a finite subset, bounds the entire residual using the marginal equations and probability budgets, and converts the result to a plaquette bound with outward spectral bounds. No optimal LP status is needed.
2. **Counterexample to sufficiency.** The final feasible vector passes all 87,929 stored linear tests and every complete matrix family specified in the note, including all 6,400 four-label and 784 seven-label conditional matrices. It also passes 112 extra signed comparisons. The rational allocation covers the directed family of page 9 at a common support parameter across classes for each input. A physical interpretation still requires the analytic premises.
3. **Failure counts.** The 1,986 failures refer to an older point on the 55,960-row model. They count ordered matrix events, not symmetry classes. The old point was feasible for the model in which it was introduced. The expanded constraints reject it.
4. **Scope of cross-checks.** The separate reconstruction shares parts of the model generator. It checks new rows, signs, weights and residual estimates independently of the optimizer. Its last round was added after the initial AI reviews. The two-class and signed allocation checks are arithmetic checks. The final page 9 argument still merits independent human review.

## Release contents

The certificate subtree includes the original verification code, compressed evidence, selected discovery logs and earlier mathematical notes. Historical notes retain their original dates and review labels, including earlier claims superseded by later tests. Some numerical transcripts include unsuccessful attempts. Only the exact checks support the displayed bounds.

The public copy removes local scratch paths from four diagnostic logs and updates the current note's front matter, AI attribution and verification instructions. Affected manifests were recomputed. The mathematical checker sources, ordered tables, rational witnesses and dual data are unchanged. The nested Star ZIP is retained for its original source checks. The top-level manifest in the certificate subtree covers the proof package, including nested manifests. Line endings inside that subtree must be preserved.

The note was built with XeLaTeX from [shared.tex](certificates/shared.tex). Its fonts are listed in [preamble.tex](certificates/preamble.tex). For rebuilding, run XeLaTeX twice on a copy of the TeX sources in a separate directory.

## Reporting a discrepancy

Use the first failing line or the smallest explicit counterexample you can find. Include the short commit ID from `git rev-parse --short HEAD`, the interpreter version, and the command you ran. For analytic objections, identify the lattice size, orientation, insertion sign or conditioning event where the reasoning fails.
