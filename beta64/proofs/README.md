# Analytic dependencies of the four-path certificate

These notes give the mathematical assumptions and reductions for [the 6.4 calculation](../README.md). They use the normalized Wilson weight with one factor per unoriented plaquette in four dimensions, on even periodic hypercubes of side at least four. Review of the analytic chain is open. Code verifies finite instances, integer matrix tests and the final arithmetic. In particular it does not prove the general transfer or infinite spectral estimates.

Start with the [slab and orientation conventions](slab.md), [common exchanges](live31.md), [tensor inequality](tensor32.md) and [translated marginals](translated32.md). The earlier [coupling-six analytic review](../../certificates/review/analytic/review.md) supplies background on the measure, transfer state and elementary reflection argument. Coefficients involving the coupling must be evaluated again at $32/5$.

## Map from the mathematics to the replay

| Part of [replay.py](../src/replay.py) | Arguments | What to check |
|---|---|---|
| Geometry and character weights | [Pair law and flux](layer19.md), [signed law](layer21.md), [directed mean](geometric.md) | Probability normalization, outgoing labels, conjugations and high representations |
| Conditional capacities | [Resolved outputs](layer22.md), [upper charges](layer23.md), [second reflection](layer24.md), [branch prices](layer25.md), [common refinement](layer26.md) | Every reused output must be covered by a valid orthogonality or common-capacity argument |
| Occupied inputs and adjacent squares | [Upper estimates](layer27.md), [seven-link geometry](layer28.md), [transfer slab](slab.md), [projection factors](projection.md) | Transposes in the retained crossings, rank factors and geometry at side four |
| Signed blocks | [Common signed matrices](layer29.md), [two ends](reflection29.md), [two orientations](symmetric29.md) | The same state appears in every measurement, with signed coefficients on off-diagonal entries |
| Conditional arms | [Continuous bounds](layer30.md), [near and far](conditional30.md), [space–time comparison](leap30.md) | Which labels can be fixed before reflection, and which must first be summed |
| Shared exchanges | [Common charges](reserve31.md), [coupled paths](crossgeo31.md), [Gram argument](path31.md), [shared variables](live31.md), [open paths](open31.md) | The two translated probability budgets constrain one exchange |
| Occupied branches | [Swap](swap31.md), [envelope](envelope31.md), [signed products](splice31.md) | Signs, fusion channels and common output costs |
| Four-path tests | [Spatial groups](fourarm32.md), [joint insertions](multipath32.md), [nonconstant modes](mode32.md), [occupied inputs](retained32.md) | Joint prices that remain valid on the ordered masks |
| Final elimination | [Tensor argument](tensor32.md), [corner conditions](translated32.md) | The 272 matrix tests, elimination of all exchange columns and the difference between probability and positive matrix extensions |

The [one-face equations](cone36.md) enforce all 288 unknown entries together. The verification covers a full-interval matrix polynomial and a separate positive representation test. The [joint result](solution36.md) combines them with the full earlier linear system to bound the minimum from both sides. The [uniform certificate](exp36.md) applies to the exact exponential and all orders of the same one-face moment test. The [joint two-face program](two37.md) prices all mixed moments of two opposite faces. The [opposite-face calculation](opposite36.md) gives a new necessary square involving a joint distribution of two traces.

The [overlap test](overlap40.md) uses a joint distribution on the six incident faces and their common links. The [checker](../src/law40.py) proves a mixture of identical independent draws for each reflected pair conditional on the other four triples and the marked link. This permits a smooth, strictly positive local density. The two explicit laws violate a further identity from deleting all six incident weights.

The [complex-trace program](trace39.md) makes the imaginary parts available on all four incident faces and restores the cross terms between the two axial sectors. Five integer certificates prove a strict increase relative to the real-trace minimum. The [full feasible point](ceiling39.md) proves a ceiling below the target and admits an everywhere positive definite polynomial matrix density. A [projection test](projection39.md) constructs a single positive measure matching every product and bounds what the earlier linear combinations can achieve.

The [four-face program](plane38.md) matches all 990 scalar entries of the shared measure for the two pairs together. Its continuous price is checked by a convex enclosure of the exponential curve. The resulting lower certificate clears the two-face upper endpoint. A [separate test](phase38.md) uses the imaginary part of one trace to exclude the four-face witness.

The [small moment tests](layer35.md) add coupled interpolation, traceless matrix factors and a common cube transition. A local certificate eliminates all 144 cube coordinates. The [one-face projection](boundary35.md) gives a separate semidefinite test and two exclusion radii.

The [cube extension](layer34.md) adds [conditional insertions](cube34.md), [six-face comparisons](cubeall34.md), pair and triple Casimir tests and more reflection directions.

The [repricing extension](repricing33.md) adds new conditional Gram tests, pooled output comparisons, translated prices and four-path profiles. It also checks all 10,836 directions from the refined calculation at six.

Notation is local to each derivation. Labels such as H and the names of intermediate assignments refer to examples used in deriving tests. The release retains the directions needed for the final certificate. Historical optimizations and their other trial vectors are outside this replay. A private path in the formulas is a path whose three links are outside the marked common link and distinct from the other paths.

The finite part of the directed-mean calculation can be checked separately with [check28.py](check28.py) and [tail28.py](tail28.py). The latter checks rational estimates used in the high-mode proof. Run commands are in [the reproduction guide](../../REPRODUCING.md).
