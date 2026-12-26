# Hostile check of the final dual

**Verdict.** The integer proof supports the stated floor. With the same multipliers a smaller residual charge gives **u_L(6) > 0.47172190**, conditional on the operator inequalities and physical interpretation of the rows. This also improves the finite relaxation floor to **y > 0.32034911**. I did not rederive the physical premises or certify optimality.

Run `OPENBLAS_NUM_THREADS=1 python3 -B check.py /path/to/build` from this directory with a trusted build. This uses standard-library Python and the supplied row generators. It evaluates no archived dual or loss routine. The earlier five-law Gram matrix index enumeration is reused. The resulting quadratic forms are evaluated independently.

## Arithmetic and failure checks

The final order is 44,482 columns, 12,600 homogeneous equations and 51,113 inequalities. Of 20,866 nonzero weights, 9,975 are on equations and 10,891 are positive weights on inequalities. Every active inequality lies in the 13,469-row search selection. No active row contains any of the 84 path variables, and neither path family has an active weight. Dropping the lone `old.rate` weight also preserves the published floor.

For normalization T, equations E, inequalities A in nonnegative form, denominator D and normalization numerator b, I collect products by column to compute

\[
 r=bT+E^Th+A^Tw-De_y.
\]

After normalizing, \(Dy\ge b-r^Tx\). The cost vector's 10,000 scale belongs to the budget constraints. The certificate targets y itself. For \(y\le1\), the original charge is the maximum positive excess per unit of square mass plus the sum of all other positive excesses. A larger y already exceeds each floor.

| Calculation | Certified y, rounded down | Certified u, rounded down |
|---|---:|---:|
| Original charge | 0.320348052091460528 | 0.471721740110856526 |
| Original charge without old.rate | 0.320348052090847899 | 0.471721740110762456 |
| One maximum per mass table | 0.320349113049163765 | 0.471721903022756787 |

The original loss divided by D lies between 0.0000013319371489904005 and 0.0000013319371489904006. For each disjoint column family with a verified budget \(\sum m_j x_j\le1\), the improved charge is \(\max(0,\max_j r_j/m_j)\). The computation verifies 15 budgets by exact row reduction or direct summation. The count and position totals equal \(1-q\). The other tables equal square normalization with positive multiplicities. This uses no probabilistic independence. Signed face coordinates still pay individually via their explicit upper bounds. The old coordinates are checked via literal equations on summed square events, the count table and the vacancy cap. The energy inequality bounds the auxiliary floor.

## Row checks

- Averaging a fixed wing over the full symmetry action reproduces all 1,003 position equations and all 288 ordered U cells. Their 120 distinct equations occupy zero-based indices 12,480–12,599, with 56 active weights.
- Independent ordered expansions reproduce both 34-matrix families, the 35 signed marginal equations and the 43 higher-cap corrections.
- Exact tensor multiplicities through order 64 with geometric tails bound t and its logarithmic derivative. The directed source scales round down while the cap mass is still nonnegative. Substitution of its possibly negative lower estimate comes next. Output costs round up, repeated columns accumulate, and each final coefficient rounds toward positive infinity. I checked all 3,617 J and 1,328 seven-label parameter choices before deduplication.
- The last 1,902 rows match in order, including 74 arm, 39 slice, one aggregated, 1,092 older Gram, 539 directed and 157 two-leg tests. Of these, 1,447 have nonzero weights and 860 reject the linked point.

No optimizer status enters these comparisons. The tighter charge applies to the given certificate only and leaves a gap to the proposed target.
