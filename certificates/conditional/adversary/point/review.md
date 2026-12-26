# The finite obstruction survives, and its objective can be lowered

The supplied final point passes the stated relaxation. My check also found a slightly stronger witness by changing only the objective coordinate after normalization. Neither point obeys all the additional conditional reflection inequalities.

## Exact primal checks

Run the following from the common parent of the source tree and the review directory. Python 3.11 or later with assertions enabled suffices. Omit the CSV option to leave the directory unchanged.

```sh
python3 -B adversary/point/check.py build --csv adversary/point/histograms.csv
```

I used the supplied row generators and stored directions. This tests the model they define. I did not use solver statuses, dual multipliers or replay outputs to establish feasibility. The test independently expands the square probabilities, reconstructs the two matrix families and evaluates every equation and inequality using integers.

- Summing 9,604 ordered square atoms on 2,888 columns gives mass $N=1440000000000000052980000$, equal to the old constant column. All 44,482 integer coordinates are strictly positive, the minimum being 7,200,000,000,000. All 12,600 equation residuals vanish and all 51,113 inequality slacks are strictly positive.
- The objective is $8040000000000000000/24000000000000000883$. Its exact gap below $67/200$ is $59161/4800000000000000176600$. The target $72t^6$ exceeds 0.409721282008 by an independent singlet series estimate. The continuous square, marked-edge, fifth-face and rotated scalar tests pass.
- The four-wing data distribute each of 4,422 orbit totals uniformly across its distinct images. The resulting 104,976 words recover all 288 raw linked leg projections. The cube uses $2x-N$ for the 32 classes without an equal opposite pair and $x$ otherwise. All 4,096 signed assignments sum to $N$ and give the specified square marginals.
- Exact rational Schur complements prove positive definiteness after the shift $-10^{-9}I$ on the probability scale. The check tests 256 ordered matrices of each size, 16 and 4, and compares the 34 representatives per family against the generated entries. That covers the claimed 680 representative pivots.

## A smaller feasible objective

The objective coordinate occurs in no equation or full matrix. For each linear inequality with positive objective coefficient $a$ and slack $s$, lowering the homogeneous objective by $s/a$ makes that row tight. Taking the minimum over 302 such rows leaves all other constraints valid. The limiting row is inequality 12717, numbered from zero among inequalities alone, in the `sec` family.

Multiply the original vector by 25,000 and set the objective entry at zero-based column 2888 to 12059992264300138611253227033. A second evaluation checks every linear row. All normalized matrix entries are unchanged. Thus

$$
\inf y_{\rm final}\le
\frac{4019997421433379537084409011}{12000000000000000441500000000}
=0.334999785119448282\ldots .
$$

This is the minimum with the other normalized coordinates fixed. The unrestricted infimum may be lower.

## The 400 omitted conditional matrices

Fix both parallel labels to vacancy. For each ordered pair of three-link histograms $g,h$, let $A_{ij}$ be the unnormalized joint mass for leg classes $i,j$ in vacancy, fundamental, dual, higher order. Set $p=A_{00}$, $S=\sum_{j>0} A_{0j}$, and $O=\sum_{i,j>0}A_{ij}$. I tested $pO-S^2$ and all 15 nonempty principal minors of each symmetric $A$.

| Outcome | Ordered pairs | Classes under exchange and simultaneous conjugation |
| --- | ---: | ---: |
| Fail both binary and full tests | 50 | 14 |
| Pass binary, fail full | 228 | 67 |
| Pass both | 122 | 38 |

Of the 278 full failures, 243 have a negative two-by-two principal minor. The remaining 35 first fail at order three. Only 32 ordered pairs fail the particular binary direction $(1,-1)$. One worst binary determinant occurs at $g=(0,1,2,0),h=(3,0,0,0)$, with

$$
(p-2S+O)/N=-1227242678099967/24000000000000000883 .
$$

The accompanying CSV identifies every ordered pair and a failing principal minor when one exists. Divide linear numerators by $N$, the binary determinant numerator by $N^2$, and an order-$r$ principal minor numerator by $N^r$.

The same failures apply to both witnesses. They show how to exclude these particular points. They do not establish that the infimum rises when the omitted conditions are imposed. This review checks finite primal feasibility and does not certify a global Wilson measure, the analytic derivation of every row, or a physical upper bound.
