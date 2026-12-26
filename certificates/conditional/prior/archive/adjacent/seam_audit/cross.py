"""Verify the cross-reflection obstruction in the original Joint point.

Run python -B cross.py with the old model.py and positive.json in ../joint,
or give the old Joint directory as a single command-line argument.
"""
from fractions import Fraction as F
from pathlib import Path
import json
import sys

source = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / "joint")
sys.path.insert(0, str(source.resolve()))
from model import emit, flips

def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)

def run():
    keys, eq, ub, _, total, _ = emit()
    x = json.loads((source / "positive.json").read_text())
    check(len(x) == len(keys) and all(type(v) is int and v >= 0 for v in x), "coordinates")
    def dot(row):
        return sum(v * x[j] for j, v in row.items())
    norm = dot(total)
    check(norm > 0 and all(dot(r) == 0 for r in eq) and all(dot(r) >= 0 for r in ub), "old LP")
    def sq(e, c, a, b, k):
        return x[keys[(*flips(e, c, a, b), k)]]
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
