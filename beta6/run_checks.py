"""Rebuild the beta=6 extension, bind the price vector and certify the floor."""
import json
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

if not __debug__:
    raise SystemExit("Python assertions must be enabled")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(HERE), str(ROOT)]

import dual
from inherited import reconstruct
from beta64.src.coef19 import parameters

INITIAL = Q("0.47305255540046")
PUBLISHED = Q("0.47341199936331")


def keep(i, tag, row):
    # Freeze the sparsity selection used for the new LP. Removal of an
    # inequality can only weaken the resulting lower certificate.
    if i < 437 + 195 or tag.startswith("arm31."):
        return True
    if tag.startswith(("arm30.", "farGram30.")):
        return False
    return len(row) <= 64 or not tag.startswith(
        ("rot29", "heavy30", "patch28", "off27", "four27"))


def additional(keys, directed):
    with TemporaryDirectory() as tmp:
        source = Path(tmp) / "columns.json"
        output = Path(tmp) / "rows.jsonl"
        source.write_text(json.dumps([list(keys), list(map(str, directed))]))
        subprocess.run([sys.executable, "-I", "-B", str(HERE / "rows.py"),
                        str(source), str(output)], check=True)
        with output.open() as stream:
            count = 0
            for i, line in enumerate(stream):
                tag, pairs = json.loads(line)
                row = dict(pairs)
                assert len(row) == len(pairs) and row
                assert all(type(j) is int and 0 <= j < len(keys) and type(a) is int
                           for j, a in pairs)
                yield tag, row
                count += 1
            assert count == 61153 + 10836


def build():
    keys, eq, old, names, chosen, intervals, directed = reconstruct()
    with ZipFile(HERE / "directions.zip") as z:
        assert z.namelist() == ["selection.json", "plans.json"]
        first, shared, other = json.loads(z.read("selection.json"))
    for group, limit in ((first, len(chosen)), (shared, 61153), (other, len(old))):
        assert group == sorted(set(group))
        assert all(type(i) is int and 0 <= i < limit for i in group)
    assert set(chosen).isdisjoint(other)
    assert (len(first), len(shared), len(other)) == (22831, 39156, 3447)
    initial = [old[i] for i in chosen]
    refined = [initial[i] for i in first]
    more = [old[i] for i in other]
    del old, names
    selected = set(shared)
    for i, (tag, row) in enumerate(additional(keys, directed)):
        if i < 61153:
            if keep(i, tag, row):
                initial.append(row)
            if i in selected:
                refined.append(row)
        else:
            if i == 61153:
                refined.extend(more)
            refined.append(row)

    def bind(rows, count, terms):
        assert len(rows) == count and sum(map(len, rows)) == terms
        fingerprint = dual.digest(keys, eq, rows)
        print("Columns, equations, inequalities", len(keys), len(eq), len(rows))
        print("Program SHA-256", fingerprint)
        return keys, eq, rows, intervals, fingerprint

    return bind(initial, 69519, 1878665), bind(refined, 76270, 2420146)


def verify(program, prices, required):
    keys, eq, rows, intervals, _ = program
    y1, debit = dual.check(keys, eq, rows, prices)
    y2 = dual.crosscheck(keys, eq, rows, prices)
    y = min(y1, y2)
    assert 0 < y < 1
    # Use the weaker endpoints of two enclosures of t and t'/t.
    lo, hi, delta, upper = intervals
    _, t, tp, target, goal = parameters(Q(6))
    assert 0 < max(lo, t[0]) < min(hi, t[1])
    assert 0 < max(delta, tp[0]/t[1]) < min(upper, tp[1]/t[0])
    u = min(lo, t[0]) + min(delta, tp[0]/t[1]) * y
    print("Nonzero multipliers", sum(w != 0 for w in prices))
    print("Normalized residual debit (units of 1e-18, upper)",
          -(-debit * 10**18 // 1))
    print("Lower y, rounded rows and original rows", dual.decimals(y1), dual.decimals(y2))
    print("Lower u", dual.decimals(u), "share", dual.decimals(y / max(72*hi**6, target[1])))
    assert goal[0] > u > required >= dual.THRESHOLD
    return u


def negative_controls(program, prices):
    keys, eq, rows, _, _ = program
    bad = prices.copy()
    bad[len(eq)] = -1
    for changed in (bad, prices[:-1], [0]*len(prices)):
        try:
            dual.check(keys, eq, rows, changed)
        except AssertionError:
            continue
        raise ArithmeticError("Invalid multiplier vector accepted")
    print("Negative, truncated and zero vectors rejected")


def main():
    if len(sys.argv) != 1:
        raise SystemExit("Usage: python3 -I -B beta6/run_checks.py")
    program, refined = build()
    prices = dual.read(HERE / "price.zip", program[-1])
    negative_controls(program, prices)
    verify(program, prices, INITIAL)
    print("Initial certificate verified", dual.decimals(INITIAL, 14))
    assert program[-1] != refined[-1]
    try:
        dual.read(HERE / "price.zip", refined[-1])
    except AssertionError:
        print("A price vector from the other model was rejected")
    else:
        raise ArithmeticError("Accepted a price vector for the wrong matrix")
    prices = dual.read(HERE / "refined.zip", refined[-1])
    negative_controls(refined, prices)
    verify(refined, prices, PUBLISHED)
    print("PASS at beta=6, strict lower bound", dual.decimals(PUBLISHED, 14))
    print("Requested threshold verified", dual.decimals(dual.THRESHOLD, 14))


if __name__ == "__main__":
    main()
