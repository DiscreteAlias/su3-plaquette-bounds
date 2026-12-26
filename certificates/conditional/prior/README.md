# Cube reflections and the four-dimensional Wilson SU(3) plaquette

Internal research record, 26 December 2026. Read Lunars-SU3-Cube-Audit.pdf first. The earlier documents in the subdirectories describe their own stages.

The model is the isotropic Wilson measure on an even periodic four-dimensional hypercube of side at least four, with one weight per unoriented face and h = Re Tr / 3. At β = 6 put t = (log ∫ exp(βh))′, δ = t′/t and y = (u_L − t)/δ. The proposed target y ≥ 72 t⁶ corresponds to u_L ≥ 0.485445154978… . It remains open.

| Stage | Columns | Equations | Linear inequalities | Verified lower y | Verified lower u_L |
| --- | ---: | ---: | ---: | ---: | ---: |
| Signed sweep | 39,934 | 11,442 | 44,633 | .31551656 | .47097985 |
| Positional four-wing law | 44,356 | 12,445 | 45,584 | .31703406 | .47121287 |
| Conditional channels | 44,482 | 12,480 | 48,373 | .31963707 | .47161256 |
| Linked leg events | 44,482 | 12,600 | 49,211 | .31994192 | .47165937 |
| Further conditional directions | 44,482 | 12,600 | 51,113 | .32034805 | .47172174 |

These are strict lower bounds rounded down. Counts exclude nonnegativity and the single mass normalization. The new models leave every earlier marginal free. No previous point is imposed. The first lift uses 320 selected directions of the four-wing matrices. The conditional and linked models start with a separate 310. All these rows follow from the complete matrices.

## Replay

Extract into a writable directory. Use Python 3.11 or later with assertions enabled. The recorded tests ran on Python 3.12. The verification commands require only the standard library.

~~~sh
python3 -B replay.py
python3 -B replay.py --full
python3 -B replay.py --prior
~~~

The first command checks the manifests and reconstructs the new systems and proofs, including the inherited signed floor. The second also rebuilds the earlier sparse exports, runs the independent geometry and transfer tests, compares every ordered block entry, and checks the projections. The third adds the inherited archive's own tests. The two options can be combined. Full verification can take several minutes and requires sufficient RAM for the large sparse systems. No network, optimizer or external model files are needed. Do not use Python optimization flags.

## Interpretation of the evidence

The integer points are nonnegative homogeneous coordinates. Divide by the square mass normalization. The positional coordinates store whole orbit masses. Square and signed table coordinates store a probability per ordered event. Multiple occurrences of a compressed column must be added. Signed cube entries without an identical opposite pair are recovered by 2x − 1 after normalization. Every other cube entry is used directly.

The first point has y just above .34 and passes the complete 34 matrices of order 16, the six binary cube matrices and the continuous square, mark and rotated scalar checks. It fails 276 of the 1,464 new directed tests. The next point has y just below .335 and passes both full families. It violates 96 of the 120 projection equations and 364 of the 838 subsequent inequalities. The linked point has y = 8040000000000000000 / 23999999999999972599. It passes every linked row, all 288 uncompressed projection cells and all 680 leading pivots after subtracting 10⁻⁹ times the identity from every matrix. These points are witnesses for specified relaxations. None is asserted to come from a Wilson lattice measure.

Within the linked model the certified bracket for the infimum is (.31994192, .33500001). The cone constraints here refer to the complete 34 four-wing and 34 signed cube matrices. Other families of directions, including older conditional Gram matrices, are finite selections. The linked point violates 52 additional ordered histogram minors. For vacant parallel labels and histograms (1,0,2,0) and (2,0,1,0), in vacancy, fundamental, dual, higher order, the value of p − 4S + 4O is less than −.000109052739. This is a valid untested direction (1,−2) for the two leg events. It separates the point with no new columns. The final model adds 1,902 tests. The linked point fails 860 of them.

A different point verifies the final model. Its y is exactly 8040000000000000000 / 24000000000000000883, strictly below .335. This proves .32034805 < inf y < .335 for the 51,113-test system with both full matrix families. The point passes all 680 leading pivots after the 10⁻⁹ shift and the continuous scalar checks. The final entries of the replay log test additional directions outside the model. Of 400 ordered exterior histogram pairs with both parallel labels vacant, 50 violate a required two-by-two minor. With histograms (0,1,2,0) and (3,0,0,0) the (1,−1) direction p − 2S + O is exactly −1227242678099967 / 24000000000000000883. A separate search finds 294 additional J events and 128 seven-label events with a failed channel choice. Those counts include symmetry-related choices. The next useful test is to enforce the 400 full conditional matrices together and reoptimize before adding any more variables.

Each lower certificate combines homogeneous equations with signed weights and homogeneous inequalities with nonnegative weights. The denominator and normalization weight are integers. The checker accumulates every column residual in two sign conventions. For y ≤ 1, the normalization controls the square coordinates together, each path slack costs at most 10,000 and each remaining coordinate at most one. A value y > 1 already exceeds every stated floor. The strongest dual uses no path or pathmargin inequalities and none of the 84 path slacks. The inherited cap proof is in audit/numeric.md. New orbit masses are bounded by their count projections. The signed encoding is bounded by construction and by the cube argument on page 4. The arithmetic checks assume the analytic kernel, transfer and projection claims. No formal proof assistant or priority determination is claimed.

## File guide

- main.tex and the accompanying PDF give the new proof and limitations. Proof-details.md expands the signed tensor, the insertions, the cap correction and the link equations.
- archive contains the signed system from the supplied audit. Its original manifests are intact. audit contains earlier supporting reviews. next contains the original cube proposal, sparse data and historical scope statements.
- fresh/geometry, fresh/transfer and fresh/blocks contain three independent attacks. fresh/conditional contains the subsequent review of the new directed comparison. Its independent arithmetic script now includes the later channel selections as well.
- calc/system34.py assembles the positional extension. calc/extra.py builds scalar rows and the signed tensor. calc/tensor_audit.py enumerates the same tensor by group generators and checks every new projection and cap row. calc/channels6.py implements the conditional gains. calc/follow.py links the U law and adds minor directions. calc/diagnose.py checks further directions. calc/continuation.py evaluates the explicit failing event and additional cuts.
- calc/verifynew.py verifies witnesses and bounds. The files under certificates are gzip-compressed JSON. The final element of each dual file is a denominator, normalization numerator and sparse weight dictionary grouped in a list. Preceding elements describe directions to regenerate. The row order is all equations followed by all linear inequalities, indexed from zero. The point files contain the homogeneous integer vectors.
- evidence contains selected numerical searches and arithmetic transcripts. The linked-search log retains a failed display assertion after serialization. It expected JSON string keys while the in-memory keys were integers. The independent replay reads the saved file, checks the keys, recomputes all sums and verifies the claimed bound. The solver's uncertain statuses, infeasible iterates and trial residuals are recorded for transparency. No solver status is used as a proof.

## Optional optimization

For a numerical rerun using the fixed directions, use NumPy and SciPy 1.17 with the bundled HiGHS Python bindings. The helper uses a SciPy internal interface that can change across releases.

~~~sh
python3 -B calc/explore.py --assemble
python3 -B calc/explore.py --seconds 350
python3 -B calc/explore.py --all --seconds 600
~~~

The default solve reuses the 13,469 selected inequalities from the final multiplier search, with all homogeneous equations. The exact verification reconstructs all 51,113 inequalities and checks that every one of the 10,891 nonzero inequality multipliers belongs to this selection. The remaining 9,975 multipliers multiply homogeneous equations. Omitting other inequalities in the numerical search can weaken the certified lower bound. It cannot strengthen it spuriously. The last command includes all linear tests. Both leave the marginals free. Numerical iterates are proposals. The saved exact proof remains independently reproducible even when a new solve stops early or gives a different objective. All complete-matrix claims are checked directly on the rational points.

The supplied audit ZIP had SHA-256 a70cbc6d10b0a50596f4ba1c1696bacb69f081966aee002aaadd418dde164bdc. Its signed input ZIP had SHA-256 c43bb7c082c61c62abb2e81c54aa1d0b4201e26a756c1355779f7b0acf221ab8.
