"""Optional price search. Run with -I -B and a new output path from the repo root."""
from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

if not __debug__:
    raise SystemExit("Python assertions must be enabled")
sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
import numpy as np
from scipy.optimize._highspy._core import _Highs as Highs
import replay
import challenge33
import layer34
import layer35
import bind33
import verify24, verify27
from graph19 import read
from newbase import t, delta

UNIT = 10**23


def account(rows, weights, columns):
    q = [0] * columns
    for row, weight in zip(rows, weights, strict=True):
        if weight:
            scale = max(map(abs, row.values()))
            for j, c in row.items():
                q[j] -= (-c * weight) // scale
    return q


def repair(s, weights):
    """Construct a directed elimination order and pay positive errors in reverse."""
    e = len(s.eq)
    rows = s.eq + [s.onevec] + s.rows
    q = account(rows, weights, len(s.k))
    roots = {s.one, s.y}
    steps = []

    def extend(i, sign):
        new = rows[i].keys() - roots
        if new:
            assert all(sign * rows[i][j] < 0 for j in new)
            steps.append((i, sign, new))
            roots.update(new)

    def extend_equations():
        for _ in range(20):
            start = len(roots)
            for i, row in enumerate(s.eq):
                coeff = [v for j, v in row.items() if j not in roots]
                if coeff and not min(coeff) < 0 < max(coeff):
                    extend(i, 1 if max(coeff) < 0 else -1)
            if len(roots) == start:
                break

    extend_equations()
    for sweep in range(3):
        start = len(roots)
        for k, row in enumerate(s.rows):
            if not sweep and s.tags[k] != 'live31.word':
                continue
            if len(row) <= 500 and all(j in roots or v < 0 for j, v in row.items()):
                extend(k + e + 1, 1)
        if all(j in roots or v <= 0 for j, v in enumerate(q)) or len(roots) == start:
            break
    # The energy inequality can cover a total only after the first
    # pass through the equations. Its cell sums are then available too.
    if any(v > 0 and j not in roots for j, v in enumerate(q)):
        extend_equations()
    for i, sign, new in reversed(steps):
        if max(q[j] for j in new) <= 0:
            continue
        r = rows[i]
        pay = max(-((-q[j]) // (-sign*r[j])) for j in new)
        weights[i] += sign * pay * max(map(abs, r.values()))
        for j, v in r.items():
            q[j] += sign * pay * v
    assert q == account(rows, weights, len(s.k))
    assert min(weights[e+1:]) >= 0 and q[s.y] > 0
    assert max(v for j, v in enumerate(q) if j not in (s.one, s.y)) <= 0
    y = Fraction(weights[e] - q[s.one], q[s.y])
    print("Exact y", y)
    assert 0 < y < 1 and t[0]+delta[0]*y > Fraction("0.50138151809077")


def model(s, stage):
    n = len(s.eq) + 1
    rows = s.eq + [s.onevec] + s.rows
    if stage == 'early':
        seed = read('dualproject33') + [0]*(len(s.rows)-layer34.START)
        dy = account(rows, seed, len(s.k))[s.y]
        seed = [(w*UNIT + dy//2)//dy for w in seed]
        dy = account(rows, seed, len(s.k))[s.y]
        keep = list(range(n))
        for i, row in enumerate(s.rows):
            w = seed[n+i]
            if (i >= layer34.START or (w > .025*UNIT and len(row) <= 64)
                    or (w > .001*UNIT and len(row) <= 12) or (i >= 158984 and w > 0)):
                keep.append(n+i)
                seed[n+i] = 0
        return keep, seed, 1370, 1e-8, dy
    if stage in ('all', 'cube', 'block'):
        return list(range(len(rows))), [0]*len(rows), 1400, 8e-9, UNIT
    follow = stage == 'follow'
    minor = stage == 'minor'
    project = stage == 'project'
    seed = {'minor': 'dualactive33', 'follow': 'dualfirst33', 'project': 'dualall33'}
    old = read(seed.get(stage, 'dualgoodx32'))
    old.extend([0] * (len(rows)-len(old)))
    dy = account(rows, old, len(s.k))[s.y]
    if follow or minor or project:
        assert dy > 0
        old = [(w*UNIT + dy//2)//dy for w in old]
        dy = account(rows, old, len(s.k))[s.y]
    else:
        assert dy == UNIT
    if project:
        keep = list(range(n))
        for i, row in enumerate(s.rows):
            if i >= 158984 or (old[n+i] > .007*UNIT and len(row) <= 42):
                keep.append(n+i)
        fixed = old.copy()
        for i in keep[n:]:
            fixed[i] = max(0, old[i] - 2*UNIT)
        return keep, fixed, 1340, 1e-8, dy
    if stage == 'active':
        # All old positive prices are free. Every added row is available.
        keep = list(range(n)) + [i for i in range(n, len(rows))
                                 if i >= n + challenge33.BASE or old[i] > 0]
        return keep, [0]*len(rows), 1300, 8e-9, dy
    wide = stage in ('first', 'follow', 'minor')
    cutoff, size, step = (5e-5, 80, 2) if wide else (.001, 42, 1)
    priority = set()
    if follow:
        cutoff, size = 2e-5, 125
        priority = set(read('priority33'))
        assert len(priority) == 990 and all(0 <= i < challenge33.BASE for i in priority)
    if minor:
        cutoff, size, step = 8e-6, 175, 3
        priority = set(read('release33'))
        assert len(priority) == 1178 and all(0 <= i < challenge33.BASE for i in priority)
    keep = list(range(n))
    for i, r in enumerate(s.rows):
        w = old[n+i]
        if (i >= challenge33.BASE or i in priority or (w > cutoff*UNIT and len(r) <= size)
                or (i >= 118607 and len(r) <= 80) or (w > 1e15 and len(r) <= 8)):
            keep.append(n+i)
    if not wide:
        kinds = {'R', 'X', 'seven', 'J', 'exchange31'}
        cols = {j for k, j in s.k.items() if j < 7586 or k[0] in kinds}
        keep = [i for i in keep if i >= n + challenge33.BASE or cols.issuperset(rows[i])]
    fixed = old.copy()
    for i in keep:
        if i >= n:
            fixed[i] = max(0, old[i] - step*UNIT)
    if minor:
        return keep, fixed, 1100, 1e-8, dy
    if follow:
        return keep, fixed, 1200, 6e-9, dy
    return keep, fixed, (1500 if wide else 470), (5e-9 if wide else 1e-8), dy


def search(s, stage, time_limit=None):
    keep, fixed, scale, tol, dy = model(s, stage)
    e = len(s.eq)
    rows = s.eq + [s.onevec] + s.rows
    residual = account(rows, fixed, len(s.k))
    residual[s.y] -= dy
    active = [rows[i] for i in keep]
    columns = sorted({j for row in active for j in row})
    ids = {j: i for i, j in enumerate(columns)}
    cost = np.array([0. if j == s.one else -residual[j]*scale/UNIT for j in columns])
    starts = np.cumsum([0]+[len(row) for row in active])
    values = np.fromiter((v/m for row in active for m in [max(map(abs, row.values()))]
                          for v in row.values()), float)
    indices = np.fromiter((ids[j] for row in active for j in row), np.int32)
    low = np.zeros(len(active))
    low[keep.index(e)] = scale
    high = low.copy()
    high[keep.index(e)+1:] = np.inf

    def solver():
        h = Highs()
        options = dict(solver="ipm", presolve="off", run_crossover="off", threads=1,
                       ipm_optimality_tolerance=tol, ipm_iteration_limit=(125 if stage in ("cube", "block") else 130),
                       small_matrix_value=1.001e-12)
        if time_limit is not None:
            options["time_limit"] = time_limit
        for k, v in options.items():
            h.setOptionValue(k, v)
        return h

    h = solver()
    n = len(columns)
    h.addCols(n, cost, np.zeros(n), np.full(n, np.inf), 0, [], [], [])
    h.addRows(len(active), low, high, len(values), starts[:-1], indices, values)
    del values, indices
    h.setOptionValue("presolve", "on")
    h.presolve()
    small = solver()
    small.passModel(h.getPresolvedLp())
    small.run()
    print("Search status", small.getModelStatus(), h.postsolve(small.getSolution()))
    raw = np.array(h.getSolution().row_dual)/scale
    for i, z in zip(keep, raw, strict=True):
        w = int(round(z*UNIT))
        fixed[i] += w if i <= e else max(0, w)
    repair(s, fixed)
    return fixed


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--stage", choices=("first", "joint", "active", "follow", "all", "minor", "project", "early", "cube", "block"), default="block")
    parser.add_argument("--time-limit", type=float, help="HiGHS time limit in seconds")
    args = parser.parse_args()
    if args.time_limit is not None and not 0 < args.time_limit < float("inf"):
        parser.error("--time-limit must be positive and finite")
    if args.output.exists():
        raise SystemExit("Choose an unused filename")
    s = replay.reconstruct()
    for step in (replay.pencils, replay.adjacent, replay.transfers,
                 replay.four_paths, challenge33.append):
        step(s)
    if args.stage in ("early", "cube", "block"):
        layer34.append(s)
    if args.stage == "block":
        layer35.append(s)
    n = {"first": 151386, "joint": 153767, "active": 153774,
         "follow": 158984, "all": 158984, "minor": 159814, "project": 160801,
         "early": layer34.FIRST, "cube": layer34.END, "block": layer35.END}[args.stage]
    s.tags = s.tags[:n]
    s.rows = s.rows[:n]
    bind33.check(s)
    weights = search(s, args.stage, args.time_limit)
    y = verify24.pair_price(s, args.stage, weights)
    assert y == verify27.pair_weights(s, args.stage, weights)
    with ZipFile(args.output, 'x') as archive:
        suffix = '35' if args.stage == 'block' else ('34' if args.stage in ('early', 'cube') else '33')
        archive.writestr(ZipInfo('dual' + args.stage + suffix + '.json'),
                         json.dumps(weights, separators=(',', ':')).encode(),
                         compress_type=ZIP_DEFLATED)


if __name__ == "__main__":
    main()
