# Regenerated lower certificates at β = 6

For the periodic, even-sided lattice in the [project statement](../README.md), the rebuilt finite system gives

$$
 y>0.3313558027314357,\qquad
 u_L(6)\ \ge\ t+(t'/t)y\ >\ 0.47341199936331.
$$

Two regenerated price vectors independently clear $0.47301626454220$. The result does not identify the historical price vector. The arithmetic certifies a necessary-condition model. Applying it to the Wilson measure requires the analytic arguments below. The target $t+72t^5t'$ remains open. The stronger certificate covers just over 80.87% of the proposed increase over $t$.

See the [reproduction guide](../REPRODUCING.md#coupling-six-regenerated-lower-certificate) for the full check. Each price archive contains an integer vector and the SHA-256 digest of its ordered program.

| Model | Inequalities | Nonzero multipliers | Lower $y$ rounded down | Strict lower $u_L(6)$ |
|---|---:|---:|---:|---:|
| [Initial](price.zip) | 69,519 | 58,057 | 0.32901493726580892 | 0.47305255540046 |
| [Refined](refined.zip) | 76,270 | 85,956 | 0.33135580273143579 | 0.47341199936331 |

The counts include signed multipliers on equations. The [direction archive](directions.zip) preserves the row choices for the second model and the additional comparison parameters. All inputs to the verification are in the repository.

## Which model is checked?

[The original construction](../certificates/README.md) provides the nonnegative coordinates, the total mass and the equations. [The reconstruction](inherited.py) regenerates the five rounds and takes the 23,584 rows specified by the fifth-round search list. This subset is a relaxation of the five-round list. All 12,602 equations and all 44,720 coordinates are retained. Equation zero identifies the old unit coordinate with total mass, normalized to one.

[The new rows](rows.py) reuse directions from the [shared data](../beta64/data) with coefficients evaluated at six. They contribute 61,153 candidates. The fixed size and family filter in [the replay](run_checks.py) keeps 45,935 of them, giving 69,519 inequalities in total. No extra free variables are introduced. Each column used in a new row must map by the full key, including ordered exterior information. Conjugations and orbit conventions must agree with the original system. The generator checks the common prefix of 7,586 keys and rejects unmapped columns. The matrix digest includes ordered keys, equation and inequality counts and the sorted integer coefficients of each row.

The refined search used two trial solutions to choose directions that violated further necessary conditions. Its row list differs from the initial list. In order, it contains 22,831 rows from the fifth-round search list, 39,156 of the shared candidates, 3,447 other inequalities from the original five-round model, and 10,836 new directions. The selection file gives zero-based indices in the three source lists. For the last group the verifier constructs one row per direction from the same generators. These include 3,686 axial and exchange comparisons, 1,704 rotation tests, 1,397 mode tests and 1,186 reflection Gram tests. The other 2,863 directions use the remaining eleven families. The trial solutions and their floating-point scores never enter the checked inequalities.

| Rows | Analytic input |
|---|---|
| Inherited rows | [Original review](../certificates/review/analytic/review.md) and [simultaneous outputs](../certificates/review/analytic/simultaneous.md) |
| 437 mixed and 195 staple comparisons | [Plane factors and Haar deletion](../beta64/proofs/layer19.md) and [local checks at six](../mixed6/README.md) |
| Single, four-edge and projected crossings | [Single crossings](../beta64/proofs/layer26.md), [corners](../beta64/proofs/layer27.md), [projected outputs](../beta64/proofs/layer28.md) |
| Directional exchange and conditional comparisons | [Rotations](../beta64/proofs/reflection29.md), [conditional matrices](../beta64/proofs/conditional30.md), [shared pricing](../beta64/proofs/leap30.md) |
| Joint paths and retained modes | [Path comparisons](../beta64/proofs/path31.md), [shared entries](../beta64/proofs/swap31.md), [product comparisons](../beta64/proofs/splice31.md), [retained modes](../beta64/proofs/retained32.md) and the [derivation index](../beta64/proofs/README.md) |

These links describe the constructions. Their numerical examples at 6.4 are specific to that coupling. The adapter [coef19.py](coef19.py) passes 6 to the character expansion in a separate interpreter and [crossings.py](../beta64/src/crossings.py) selects the corresponding 14 lower endpoints. The gap tests use the original [signed bounds](../certificates/charge.py) and the two-ended [higher-character tests](../beta64/src/heavy30.py). The directed gaps are at most $3t_{\rm lo}^2$ times the verified relative gaps. The analysis uses the unit energy charge as a minimum away from the vacuum. It requires no assertion that the merged heavy charge exceeds three at six.

## Spectral inputs at six

Use $x=\beta/6=1$ and the notation of [the walk argument](../beta64/proofs/geometric.md). The following changes to that argument are important.

1. [finite.py](finite.py) performs the same degree-670 walk on the $2^{-3072}$ grid with division by $k$ at step $k$. Each downward rounding error contributes at most $e^6<2187$ grid units per order after propagation. The tail starts at $6^{671}/671!$ and has ratio at most $6/672$. The check encloses $t$ between 0.4225317396499834 and 0.4225317396499836. The directed logarithm sum on every nontrivial label below height 400 is at least $-19(3d_S)$ in sixteenths. This gives $g(S)\ge 2^{-19/16}>0.438>t$. The vacuum has equality $g(0)=t$.
2. The same intervals test 80,200 source labels and 239,800 directed modes. With $a=\sum_j C_{R_j}/C_S$, the affine tests bound the singlet or alternating contribution plus $b\,ta$ at each of the twelve offsets in the table. Nonnegative spectral weights allow lower endpoints term by term. The alternating contribution is computed by subtracting the sextet from the same lower sums, so its weights are exactly the complements of the sextet weights. The other two tests bound the sextet and octet directly, including their exceptional vacuum transitions.
3. For height $h\ge400$, [tail.py](tail.py) checks the estimates in sections 2–4 of the walk argument at $x=1$. In the endpoint comparison replace 31 and 40 by 21 and 22. The two end regions cost less than $0.0063 F$. Including the remaining shifts gives a loss less than $0.026 F$. The good-shift comparison factor exceeds $0.746$.
4. At $x=1$ the estimate for $v_2/v_3$ needs the additional factor $(h+3)/(h+2)$. Indeed $C(C+2)\le(C+1)^2$ and $A+2\ge A$. Its extra logarithmic cost is at most $(D_3-1)/(h+2)\le(1+2/402)/402$. The original logarithmic estimate of $1.13$ therefore becomes $1.14$. The cube root of the resulting product exceeds $0.630$. Hölder gives $g(S)>(1-0.026)\,0.746\,0.630>0.45$.
5. For the retained modes use section 5 of the walk argument. Pairing the monomials gives $ta\ge10t>4.19$. This clears each affine test using its offset alone. The octet lower bound exceeds $0.485$, and the sextet exceeds $0.308$ even in the two exceptional high families, where the comparison uses $(1-0.026)\,0.746\,12t/4$. Conjugation covers the other orientation.

## How to check a multiplier

Write the integer equations and inequalities as $r_i X=0$ and $r_i X\ge0$, respectively. The stored prices $w_i$ are signed on equations and nonnegative on inequalities. For $m_i=\max_j |r_{ij}|$, [dual.py](dual.py) computes

$$
 c_j=\sum_i \left\lceil w_i r_{ij}/m_i \right\rceil.
$$

The common scale $10^{23}$ cancels. Since $X\ge0$, rounding up preserves $cX\ge0$. If $y\ge1$ the desired lower bound is immediate. Otherwise use the [original coordinate caps](../certificates/conditional/certify400.py), one for the ordinary coordinates and 10,000 for any slack of type "sl". Let $o$ be the unit column. With $c_y>0$,

$$
 y\ \ge\ \min\left(1,\frac{-c_o-\sum_{j\ne o,y} M_j\max(c_j,0)}{c_y}\right).
$$

The initial search returned an unknown status after postsolve. The refined search reached its time limit after 98 interior-point iterations. Neither solver objective is used in the proof. The optional search script fixes the refined iteration count at 98. The positive-residual charges divided by $c_y$ are at most 0.000034808629058230 and 0.000000000000658828, respectively.

An additional check replaces $w_i/m_i$ with the integer $\lfloor D w_i/m_i\rfloor$ at a common large scale $D$, then feeds the unscaled rows to the [archived verifier](../certificates/conditional/prior/archive/adjacent/src/verify.py). The checks share the matrix and input prices. They accumulate and bound residuals separately. Each pair agrees through the displayed digits of $y$. The replay also tests that prices from the initial model are rejected when paired with the refined matrix.

The replay takes the smaller of the two results and the weaker endpoints of two rational evaluations of $t$ and $t'/t$. The reported lower bound is rounded down. Negative inequality prices, a truncated price list and an all-zero list are tested as negative controls. The [optional refit](refit.py) uses a numerical solver for discovery and repeats the exact checks before writing a new price archive.
