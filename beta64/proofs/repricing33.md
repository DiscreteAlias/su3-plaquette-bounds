# Repricing and separating the four-path example

Use $B=32/5$ throughout. The [original example](../README.md#what-the-witness-establishes) fixes all 46,052 coordinates as integer numerators over the value of the unit coordinate. To test a row, form its integer dot product with those numerators. Its sign is exact. The [audit](../src/challenge33.py) also tests for repeated coefficient dictionaries within the additions and checks which rows omit all 4,128 exchange columns.

| Additional block, in row order | Rows | Negative on the example | Negative with no exchange column |
|---|---:|---:|---:|
| Directions from six | 10,836 | 378 | 378 |
| Previously unpriced mask comparisons | 2 | 2 | 2 |
| First adaptive directions | 9,410 | 9,410 | 9,410 |
| Joint comparisons | 2,381 | 2,381 | 2,371 |
| Four-path profiles | 7 | 7 | 4 |
| Total | 22,636 | 12,178 | 12,165 |

The 22,636 added coefficient dictionaries are pairwise distinct. One also appears in the original list, at zero-based indices 64,967 and 133,212 in the combined system. It passes at the example. The last column certifies exclusion for *every* choice of exchange variables at fixed measured marginals. It gives no lower bound by itself when the measured coordinates also move.

## Which data transfer between couplings

The input at six consists of 15 families of search directions in [plans.json inside the direction archive](../../beta6/directions.zip). The code checks its digest and regenerates each direction at the new coupling. In particular the coefficients for the representation weights and their spectral envelopes use the 6.4 bounds. No LP multiplier at six enters the certificate.

Some plans also specify integer prices for several matrix inequalities. A price feasible at six may fail the pivot tests at $32/5$. The [support check](../src/transport33.py) retains a valid price. On failure it scales the entries by successive percentages from a fixed list, rounds down and decreases each diagonal by eight units in the integer representation. It accepts a replacement only after the original exact matrix tests pass at $32/5$. This changes 385 charged, 979 leap and 556 splice records. All 10,836 plans produce a checked row.

## New comparisons

The first adaptive block has 9,345 further directions in existing families and 65 [conditional corner tests](corner33.md). The joint block adds 20 corner tests, 26 forward tests, 1,038 [pooled output comparisons](pooled33.md), 1,281 [signed Gram comparisons](matrix33.md), 15 [joint profiles](multipath32.md) and one [translated comparison](translated33.md). A [second expansion](../src/crosscheck33.py) checks all 2,430 new corner, forward, pooled and signed Gram rows coefficient by coefficient.

The [seven additional profiles](skew33.md) use a common four-path tensor and the [integer matrix check](tensor32.md). For the [first profile](../separators/tensor33.tsv), divide the positive and negative contributions by the largest absolute coefficient and the unit numerator. The supply is about 0.02498021749248 and the demand is about 0.02644466332797. Their difference exceeds 0.00146444 in favor of the demand. This 109-term test uses only measured coordinates. Three other profiles retain signed exchanges, so their individual violations can depend on the particular choice of those exchanges.

## Refitting and certifying

The [search](../refit.py) works in the dual. It leaves the measured coordinates and exchange variables free to readjust subject to the finite comparisons. The first and joint searches retain different parts of the old dual and optimize over the remaining multipliers. The first uses the first 151,386 inequalities, the joint search the first 153,767. Every repriced direction is available in both. Rows beyond a checkpoint carry zero weight in its certificate.

The numerical searches returned unknown status. We round proposed multipliers to integers and repair any positive unwanted column totals using exact multiples of the existing comparisons and equalities. The [two integer calculations](../src/results33.py) check the final weights from scratch with the [same upward rounding rule](../README.md#how-the-original-lower-bound-is-certified) as in the original program. For the first partial refit they give

$$
y\ge\frac{39064029268688456063137}{100000000001481473446238}.
$$

The joint partial refit gives $y\ge39017329988758623803787/10^{23}$. These are feasible dual witnesses. The calculations do not establish optimality. The Wilson measure interpretation requires the analytic hypotheses of the [underlying comparisons](README.md).
