"""Integer check for the spectator-histogram obstruction in the earlier Joint point.

Run python -B separator.py with the old model.py, mixed.py, star/, forms.txt,
extra.txt and positive.json available in ../joint, or give their directory as
the single command-line argument. The operator arguments are in separator.md and cross.md.
"""
from fractions import Fraction as F
from pathlib import Path
import json
import sys

source = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / "joint")
sys.path.insert(0, str(source.resolve()))
from model import emit, flips
from mixed import A, TA, T_LO, T_HI, FUND, step, check, directed_low_degrees

def run():
    directed_low_degrees()
    check(2 * (2 - 3 * T_HI) > 3 * T_HI and (3 - 3 * T_HI) / 2 > 3 * T_HI - 1, "pairing")
    check(set(step(FUND, False)) == {(0, 1), (2, 0)}, "fusion")
    check(A[FUND] == A[0, 1], "conjugation")
    check(9 * T_LO**5 > F(121, 1000), "lower coefficient")
    # For the 6 output, v_36=(2/3)*lambda_3/lambda_6.
    # Cauchy with weights 1/3, 2/3 leaves just lambda_3/lambda_6.
    check(2 * (A[FUND] + TA) / A[2, 0] < F(3108, 1000), "upper coefficient")
    keys, eq, ub, _, total, _ = emit()
    x = json.loads((source / "positive.json").read_text())
    check(len(x) == len(keys) and all(type(v) is int and v >= 0 for v in x), "coordinates")
    def dot(row):
        return sum(v * x[j] for j, v in row.items())
    norm = dot(total)
    check(norm > 0 and all(dot(r) == 0 for r in eq) and all(dot(r) >= 0 for r in ub), "old LP")
    def hist(e, g):
        return x[keys["hist", e, g]]
    def sq(e, c, a, b, k):
        return x[keys[(*flips(e, c, a, b), k)]]
    # Check the exact counting decomposition of each mass used below.
    for e, js, cls in [(0, (1,), 1), (1, (2,), 2), (1, (3, 4, 5, 6), 3)]:
        tags = sum(g[cls] * x[j] for name, j in keys.items()
                   if name[:2] == ("hist", e) for g in [name[2]] if g[0] == 2)
        squares = sum(sq(e, c, a, b, 2) for c in js for a in range(7) for b in range(7))
        check(tags == 4 * squares, ("count", e, cls))
    low = 4 * sq(0, 1, 0, 0, 2) - 2 * hist(0, (2, 2, 0, 0)) - hist(0, (2, 1, 0, 1))
    out1 = 2 * hist(1, (2, 0, 2, 0))
    out2 = hist(1, (2, 0, 1, 1))
    lhs = F(121 * low, 1000 * norm)
    rhs = F(1000 * out1 + 3108 * out2, 1000 * norm)
    y = F(x[keys["y",]], norm)
    check(F(".3139999") < y < F(".3140001"), "point")
    check(F(".01018") < lhs < F(".01020") and F(".00040") < rhs < F(".00041"), "separator")
    print("y", y, float(y))
    print("lhs", lhs, float(lhs))
    print("rhs", rhs, float(rhs))
    print("excess", lhs - rhs, float(lhs - rhs))
    print("PASS. The old point violates the necessary spectator inequality.")

    # Cross-reflection separator. See cross.md.
    p = sum(sq(0, 0, 1, 0, k) for k in range(4))
    q = sq(1, 1, 1, 0, 2)
    r = sq(1, 0, 1, 0, 2)
    y = F(x[keys["y",]], norm)
    left = F(p + 144 * q, norm)
    right = F(24 * r, norm)
    check(F(".3139999") < y < F(".3140001"), "point")
    check(F(".04705") < left < F(".04707") and F(".14639") < right < F(".14641"), "separator")
    print("y", y, float(y))
    print("p, q, r", *(float(F(a, norm)) for a in (p, q, r)))
    print("left", left, float(left))
    print("right", right, float(right))
    print("excess", right - left, float(right - left))
    print("PASS. The old point fails the cross-reflection test at fixed square coordinates.")
if __name__ == "__main__":
    run()
