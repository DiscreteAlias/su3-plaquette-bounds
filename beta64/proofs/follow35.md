# What the unrestricted refit leaves unresolved

The [trial archive](../data/search35.zip) preserves the primal values from the 170,833-inequality search. It is an input for choosing further inequalities. The [lower certificate](../data/blockprice35.zip) uses only the multipliers. Neither inequality derived below enters that certificate.

## Restoring the trial

The file contains a single JSON array called `search35.json`. Divide its signed integers by $2^{100}$ to recover all 46,052 binary64 values in the [checked column order](../src/bind33.py). The array includes zeros for unused columns. In a Python session with the repository root as the current directory, the following reads the vector without an optimizer.

~~~python
import json
from zipfile import ZipFile

with ZipFile("beta64/data/search35.zip") as archive:
    raw = json.loads(archive.read("search35.json"))
trial = [v / (1 << 100) for v in raw]
~~~

The raw vector has five negative entries with absolute values below $10^{-12}$. The [checker](../src/follow35.py) constructs a diagnostic copy by multiplying the exact dyadic fractions by $10^{14}$, rounding to nearest with ties to even, clipping negative integers to zero and interpreting the integers in units of $10^{-14}$. Its charge coordinate is 0.39708131132377. The cube and vertex totals each exceed one by $2\cdot10^{-14}$. Neither vector is a feasible primal certificate.

| Coordinates, zero based | Number | Sum of absolute changes from the previous rounded trial |
|---|---:|---:|
| Cube, 4591 through 4734 | 144 | 0.15342273087948 |
| Vertex, 4735 through 6257 | 1,523 | 0.17403845916668 |

The sums use the two rounded inputs. They measure the displacement between these particular searches, without giving a minimum displacement for the full set of inequalities.

## Two contacts pass separately and fail jointly

Take one plane face, leave the other three untouched, and fix the interpolation endpoint at $-1/2$. Let $M(a)$ be the seven by seven [scalar residual matrix](delete35.md) at contact $a$. This means $\sum_i d_i(a) C_i$ with the [ordered slices](boundary35.md) and the character coefficients $d_i(a)$ of the normalized remainder. The rounded trial satisfies

$$
 M(1/5)\succ 0.00009\,I,\qquad M(11/20)\succ 0.0004\,I.
$$

To verify this use directed coefficient endpoints at scale $10^{14}$, giving entrywise lower and upper matrices $L,U$ after contraction against nonnegative ordered masses. Both are symmetric. The largest row sum $\rho$ of $U-L$ bounds the spectral norm of $M-L$. For each displayed threshold $t$ the checker verifies strictly positive Schur pivots of $L-(\rho+t)I$ with exact fractions. This proves the two matrix tests for all directions at those two contacts.

Now let $v=(0,1,-1,4,-4,0,0)$. Apply the [two-contact test](paired35.md) to $6v$ at $1/5$ and $-v$ at $11/20$. The checked integer row $r$ has 971 nonzero entries. For the diagnostic integer array $z$ before division by $10^{14}$,

$$
 r\cdot z=-19217325967368691557474,\qquad \|r\|_\infty=685834686786 .
$$

Thus the joint test is strictly negative even throughout a closed $\ell_1$ ball of radius **0.00028** about the rounded vertex masses. Indeed the largest possible increase in $r\cdot z$ is at most $10^{14}\|r\|_\infty$ times the radius. Other coordinates are unrestricted.

There is also a simpler failure away from these contacts. At $-1/10$ the one-contact test with $v$ gives $r\cdot z=-47839027760195602124541$ and $\|r\|_\infty=960304389879$. It excludes the closed ball of radius **0.00049** by the same argument. Thus the claim of separate positivity is limited to the two stated contacts.

These examples motivate reoptimizing directions as the masses move. They exclude the specified neighborhoods. The objective could stay unchanged with different marginals.
