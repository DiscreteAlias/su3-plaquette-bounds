# Small moment tests at β = 6.4

The [local convergence proof](../../pressure/local_moments.md) exchanges configurations across a boundary. Here we use a boundary small enough to handle explicitly. We also retain a two-copy transition on a cube. These are necessary tests of local consistency. The semidefinite convergence theorem uses a complete moment space and gives no error bound for this selected linear program.

## What the new tests retain

* At a spatial site plane the two halves are independent reflected copies conditional on the plane links. A [nonnegative residual of the normalized Wilson weight](delete35.md) can therefore multiply a reflected square. The residual uses the exponential and a polynomial of degree at most two. After dividing off the Wilson weight, every term is a known combination of the seven labels on that face.
* The [coupled interpolation test](paired35.md) retains correlations between two different choices of the interpolation node. The proof works for any finite number of nodes. It includes an example where every scalar compression has a representing probability measure and no common positive matrix measure exists. We use two nodes in the calculation.
* The [traceless matrix tests](gradient35.md) keep the Gram matrix of a plaquette matrix and its adjoint after removing the trace. The scalar bounds in the convergence proof use just norms. Keeping the cross term also fits in the same character table.
* On the [twelve-link cube](coherent35.md), the determinant test from two copies of the state prices the transition between vacuum and a real trace ray. Use the same eight spectator bits to price that transition in all eight frames for each face. All six active faces share one operator norm bound.

The [direction archive](../data/blocktests35.zip) contains the integer profiles, a rounded numerical trial and a separate rational obstruction on a subset of coordinates. They play different roles.

The [one-face moment program](boundary35.md) gives a finite test for the matrix measure on one trace coordinate with an explicit exponential error. A direction already in the refit rules out two entire neighborhoods in the 1,523 vertex masses.

## Counts on two reference vectors

The first vector is the primal trial returned by the earlier unrestricted 165,453-row search, rounded to a grid of spacing $10^{-14}$. Its charge coordinate is 0.39605969520630. This is an input for choosing tests, with no claim of primal feasibility. The second is the older exact assignment at approximately 0.50295197378. It was already excluded by earlier tests. The [replay](../src/layer35.py) checks every sign in this table with integers.

| Comparison | Added rows | Negative on rounded trial | Negative on older assignment | Positive prices |
|---|---:|---:|---:| ---: |
| Further cube reflection | 27 | 9 | 2 | 26 |
| Cube transition | 221 | 214 | 221 | 221 |
| Scalar boundary interpolation | 128 | 128 | 41 | 128 |
| Paired interpolation | 74 | 74 | 14 | 74 |
| Traceless matrix and sign projections | 205 | 205 | 38 | 205 |
| Opposite pair and three-slot channels | 20 | 20 | 0 | 20 |
| Earlier axial tests in new directions | 57 | 57 | 0 | 52 |
| Other reflection directions | 1,180 | 1,180 | 97 | 1,164 |
| Mark Gram matrices | 182 | 182 | 4 | 0 |
| Updated spatial comparisons | 3,286 | 3,286 | 231 | 3,256 |
| **Total** | **5,380** | **5,355** | **648** | **5,146** |

Counts are indexed rows. In particular, two of the 27 reflection profiles give the same primitive row. All 221 cube transition rows are distinct. The last five families use the existing [pair](layer19.md), [color](layer34.md), [reflection](layer21.md) and [spatial](repricing33.md) comparisons with newly selected prices. The program has 46,052 coordinates, 10,570 equalities, one normalization and 170,833 indexed inequalities.

## A repair that fails even after all cube probabilities can change

The rational local example in [the cube proof](coherent35.md) uses the 42 equations for cube and neighboring probabilities. Its 1,167 neighboring coordinates differ from the rounded trial by less than $10^{-12}$ each. Its cube masses strictly satisfy the 341 older cube rows and the 27 additional reflection rows. They violate 207 of the 221 transition rows.

The [exact projection](../src/projection35.py) combines 35 inequalities with 42 signed equality multipliers. It eliminates all 144 cube variables using their nonnegativity. The remaining inequality fails even if every displayed neighboring coordinate moves by $10^{-8}$. A [second implementation](../src/crosscheck35.py) rebuilds the cube prices using vertex permutations and a rank-one norm test. The optimization is free to change the neighboring coordinates as well.

## Unrestricted result

The [global certificate](../data/blockprice35.zip) raises the conditional lower bound from 0.50234085921456 to **0.50248147720298** at $b=32/5$. All 181,404 prices were allowed to change in the search. The exact certificate assigns positive prices to 151,556 earlier rows and 5,146 of the 5,380 additions. The positive price counts in the table record which inequalities occur in this certificate. They cannot apportion the gain among groups.

HiGHS reached its 125-iteration limit. The reported relative primal-dual gap was 1.018e-06. The [two integer pairings](../src/results33.py) establish the lower bound independently of solver convergence. No optimum or feasible primal vector is asserted.
