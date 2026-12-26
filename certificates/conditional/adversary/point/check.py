#!/usr/bin/env python3
"""Independent primal arithmetic for the 51,113-test model at beta = 6.

From the common parent, run
    python3 -B adversary/point/check.py build [--csv histograms.csv]
The build argument must be the trusted source tree. We execute its *generators*,
never its proof checkers, and read no replay text or solver output.
"""
import argparse
import csv
import gzip
import json
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations
from math import factorial
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

C = range(4)
BAR = (0, 2, 1, 3)
HIST = [g for g in product(C, repeat=4) if sum(g) == 3]
SHIFT = 10**9
Y0 = F(8040000000000000000, 24000000000000000883)
Y1 = F(4019997421433379537084409011, 12000000000000000441500000000)


def data(root, name):
    with gzip.open(root / "certificates" / (name + ".json.gz"), "rt") as f:
        return json.load(f)


def orbit(seed, generators):
    """Transitive closure under generators, retaining each image once."""
    seen = {seed}
    pending = [seed]
    while pending:
        for w in generators(pending.pop()):
            if w not in seen:
                seen.add(w)
                pending.append(w)
    return seen


def jkey(i, j, g, h):
    def moves(s):
        a, b, u, v = s
        yield b, a, u, v
        yield a, b, v, u
        yield BAR[a], BAR[b], tuple(u[k] for k in BAR), tuple(v[k] for k in BAR)
    return "J", (0, 0, *min(orbit((i, j, g, h), moves)))


def assemble(root):
    # Reuse production row generators, including the inherited sweep. The
    # multiplier fields in the three direction containers are discarded.
    sys.path[:0] = [str(root / "calc"), str(root / "fresh" / "blocks")]
    from system34 import assemble as generate, append, bridge
    from extra import tie, tensor, start, conditional, tcut, row
    from channels6 import channel_rows
    from cuts import load
    from extras import u_equations

    system, B = generate(check=False)
    keys, eq, ine, _, _, _ = system
    tie(system)
    _, M = tensor(system)
    start(system, M)

    def directions(groups, allow_old):
        for wings, cubes, js, old in groups:
            append(system, B, wings)
            for i, v in cubes:
                assert 0 <= i < 34
                tcut(system, M, i, v)
            if js:
                assert all(0 <= a < 1000 and b == c == 0 for a, b, c in js)
                conditional(system, js)
            if old:
                assert allow_old and all(kind == "M" for kind, _, _ in old)
                load(keys, old, lambda r, label: row(system, r, label))

    def minor_rows(entries):
        # Expand both off-diagonal positions separately for each ordered pair.
        for index, ell in entries:
            assert 0 <= index < 400 and type(ell) is int
            a, b = divmod(index, 20)
            v = (ell, -1000, -1000, -1000)
            r = Counter()
            for i, j in product(C, repeat=2):
                r[keys[jkey(i, j, HIST[a], HIST[b])]] += v[i] * v[j]
            row(system, r, "fixedMinor")

    groups, channels, _ = data(root, "channel-dual")
    directions(groups, False)
    channel_rows(system, channels)
    assert (len(eq), len(ine)) == (12480, 48373)
    pos = list(bridge.lines(root / "next" / "sparse" / "position.jsonl.gz"))
    original = {k: j for k, j in keys.items() if j < 39934}
    eq.extend(dict(r) for r in u_equations(original, pos))
    channels, minors, _ = data(root, "linked-dual")
    channel_rows(system, channels)
    minor_rows(minors)
    assert (len(eq), len(ine)) == (12600, 49211)
    groups, channels, minors, _ = data(root, "further-dual")
    directions(groups, True)
    channel_rows(system, channels)
    minor_rows(minors)
    return system, B, M


def linear(system, x, target):
    keys, eq, ine, cost, total, names = system
    assert len(x) == len(keys) == 44482 and sorted(keys.values()) == list(range(len(x)))
    assert min(x) >= 0 and all(type(i) is int for i in x)
    assert len(eq) == 12600 and len(ine) == len(names) == 51113

    def evaluate(r):
        assert r and all(type(j) is int and 0 <= j < len(x) and type(a) is int
                         for j, a in r.items())
        return sum(x[j] * a for j, a in r.items())

    for i, r in enumerate(eq):
        assert evaluate(r) == 0, ("equation", i)
    slacks = list(map(evaluate, ine))
    assert min(slacks) >= 0, ("inequality", slacks.index(min(slacks)))
    assert cost == {keys["y",]: 10000}
    N = evaluate(total)
    assert N == x[keys["old", "one"]] > 0
    y = F(x[keys["y",]], N)
    assert y == target < F(67, 200)
    print("Linear", len(eq), len(ine), "binding", slacks.count(0),
          "minimum coordinate", min(x))
    print("Mass", N, "y", y, "gap to 0.335", F(67, 200) - y, flush=True)
    return N, slacks


def tighten(system, x, N, slacks):
    # Find the exact lower endpoint along the y coordinate alone.
    keys, eq, ine, _, total, names = system
    j = keys["y",]
    assert j not in total and all(not r.get(j) for r in eq)
    choices = [(F(s, r[j]), i) for i, (s, r) in enumerate(zip(slacks, ine)) if r.get(j, 0) > 0]
    assert len(choices) == 302 and min(slacks) > 0
    decrement, i = min(choices)
    endpoint = x[j] - decrement
    assert i == 12717 and names[i] == "sec" and endpoint / N == Y1 < Y0
    scale = endpoint.denominator
    x1 = [v * scale for v in x]
    x1[j] = endpoint.numerator
    print("Fixed-marginal improvement at zero-based inequality", i, names[i],
          "scale", scale, "new y numerator", x1[j])
    N1, slacks1 = linear(system, x1, Y1)
    assert N1 == scale * N and slacks1[i] == 0
    assert all(x1[k] * N == v * N1 for k, v in enumerate(x) if k != j)
    # The independent PSD constructions use only position and faces coordinates.
    assert all(k != j for key, k in keys.items() if key[0] in ("position", "faces"))


def shifted_pd(A, N):
    # Exact rational Schur complements for 10^9 A - N I. Unnormalized A.
    n = len(A)
    assert all(len(r) == n for r in A)
    assert A == [list(c) for c in zip(*A)]
    C0 = [[F(SHIFT * u - N * (i == j)) for j, u in enumerate(r)] for i, r in enumerate(A)]
    while C0:
        z = C0[0][0]
        assert z > 0, ("nonpositive shifted pivot", n, n - len(C0))
        C0 = [[r[j] - r[0] * C0[0][j] / z for j in range(1, len(C0))] for r in C0[1:]]
    return n


def constants():
    # m[n] counts singlets in (3 + bar(3))^n. A_r = sum m[n]/(n-r)!.
    # m[n] <= 6^n bounds each omitted series geometrically. Then
    # t = A_1/(6 A_0) and rho = A_2 A_0/A_1^2 - 1.
    order = 60
    counts = Counter({(0, 0): 1})
    m = []
    shifts = ((1, 0), (0, 1), (1, -1), (-1, 1), (-1, 0), (0, -1))
    for n in range(order + 1):
        m.append(counts[(0, 0)])
        assert sum(k * (i+1) * (j+1) * (i+j+2) // 2
                   for (i, j), k in counts.items()) == 6**n
        nxt = Counter()
        for (i, j), k in counts.items():
            for a, b in shifts:
                if i+a >= 0 and j+b >= 0:
                    nxt[i+a, j+b] += k
        counts = nxt
    low, high = [], []
    for r in range(3):
        val = sum(F(m[n], factorial(n-r)) for n in range(r, order+1))
        tail = F(6**(order+1), factorial(order+1-r)) / (1-F(6, order+2-r))
        low.append(val)
        high.append(val+tail)
    tl, th = low[1] / (6*high[0]), high[1] / (6*low[0])
    rl = low[2] * low[0] / high[1]**2 - 1
    rh = high[2] * high[0] / low[1]**2 - 1
    assert F(".409721282008") < 72*tl**6 < 72*th**6 < F(".409721282009")
    assert 0 < rl < rh
    return 18*th**6, rh


def square(system, x, N):
    keys, _, _, _, total, _ = system
    conjugate = (0, 2, 1, 4, 3, 5, 6)
    coarse, visits = Counter(), Counter()
    for e, c, a, b in product(range(7), repeat=4):
        for k in C:
            word = min((z[e], z[c], z[i], z[j], k)
                       for i, j in ((a, b), (b, a)) for z in (range(7), conjugate))
            idx = keys[word]
            visits[idx] += 1
            coarse[tuple(min(u, 3) for u in (e, c, a, b))] += x[idx]
    assert len(visits) == 2888 and sum(visits.values()) == 9604
    assert dict(visits) == total and sum(coarse.values()) == N
    vacancy = sum(m for w, m in coarse.items() if w[0] == 0)
    assert vacancy == N - x[keys["old", "q"]]
    print("Square normalization", len(visits), "columns,", sum(visits.values()), "ordered atoms")
    return coarse, vacancy


def scalars(keys, x, N, sq):
    p = sq[0, 0, 0, 0]
    S = sum(sq[0, 0, 0, a] for a in (1, 2, 3))
    O = sum(sq[0, 0, a, b] for a, b in product((1, 2, 3), repeat=2))
    fc = sum(sq[a, a, a, a] for a in (1, 2))
    Q = sum(m for w, m in sq.items() if w[0] in (1, 2))
    G = sum(sq[0, a, a, a] for a in (1, 2))
    D = x[keys["old", "z"]]
    assert 0 < D < p < N
    # All real trial scales by maximizing two concave quadratics.
    w, rho = constants()
    assert p > F(G, 6)
    assert fc * p > w * (p + rho * D)**2
    assert Q * (p - F(G, 6)) > 4 * w * (p + rho * D)**2
    # Binary fifth-face lower bound and rotated two-scale Young inequality.
    assert O * D > (S - D)**2
    a, b = (p - D) * (p + S), D * (S + O)
    assert a > 0 and b > 0 and 4*a*b > ((p + S)**2 - a - b)**2
    print("Continuous scalar checks and independent one-plaquette series passed")


def matrix_values(terms, x, offset):
    return [[sum(a * x[offset+j] for j, a in cell.items()) for cell in r] for r in terms]


def cube(keys, x, N, sq, M):
    def moves(w):
        # Permute the pairs, reverse one pair, and conjugate all the labels.
        yield w[2:] + w[:2]
        yield w[2:4] + w[:2] + w[4:]
        yield (w[1], w[0]) + w[2:]
        yield tuple(BAR[i] for i in w)

    decoded, classes = {}, 0
    for key, idx in keys.items():
        if key[0] != "faces":
            continue
        word = sum(key[1], ())
        images = orbit(word, moves)
        assert min(images) == word and not images.intersection(decoded)
        signed = all(i != j for i, j in key[1])
        classes += signed
        assert 0 <= x[idx] <= N
        val = 2*x[idx]-N if signed else x[idx]
        decoded.update(dict.fromkeys(images, val))
    assert len(decoded) == 4**6 and classes == 32 and sum(decoded.values()) == N
    assert sum(decoded[0,0,0,0,i,j] for i, j in product(C, repeat=2) if i) == x[keys["old", "z"]]
    reps = []
    for w in product(C, repeat=4):
        A = [[decoded[w + (i, j)] for j in C] for i in C]
        assert sum(map(sum, A)) == sq[w]
        assert shifted_pd(A, N) == 4
        if min(orbit(w, moves)) == w:
            reps.append(A)
    assert len(reps) == len(M) == 34
    assert reps == [matrix_values(m, x, 0) for m in M]
    print("Signed cube", len(decoded), "assignments,", len(reps),
          "representatives, 256 shifted matrices and square marginals passed")


def letter(c, a, b):
    u, v = int(a > 0), int(b > 0)
    if not c and u+v == 1:
        t = 6 if max(a, b) == 3 else 1
    else:
        t = ((0, None, 3) if not c else (7 if c == 3 else 2, 4, 5))[u+v]
    return c, u, v, t


def wings(keys, x, N, vacancy, B):
    def moves(w):
        yield w[1:] + w[:1]
        yield w[::-1]
        yield tuple((c, b, a, t) for c, a, b, t in w)
        yield tuple((BAR[c], a, b, t) for c, a, b, t in w)

    alphabet = {letter(*word) for word in product(C, repeat=3)}
    assert len(alphabet) == 18
    allwords = set(product(alphabet, repeat=4))
    # The group has size 32. Multiplying all masses by 32 avoids rounding.
    tables = {c: [[0]*16 for _ in range(16)] for c in product(C, repeat=4)}
    cells, classes = Counter(), 0
    for key, idx in keys.items():
        if key[0] != "position":
            continue
        classes += 1
        word = key[1]
        images = orbit(word, moves)
        assert min(images) == word and images <= allwords and 32 % len(images) == 0
        allwords.difference_update(images)
        mass = x[idx] * (32 // len(images))
        for w in images:
            c = tuple(z[0] for z in w)
            i, j = (sum(z[k] << q for q, z in enumerate(w)) for k in (1, 2))
            tables[c][i][j] += mass
            # A fixed first position is uniform over distinguished wings.
            u = tuple(int(q > 0) for q in c[1:])
            d = int(not ((i | j) >> 1))
            cells[w[0], (u, d)] += mass
    assert not allwords and classes == 4422 and sum(cells.values()) == 32*vacancy
    assert len(B) == 34
    for c, A in tables.items():
        assert shifted_pd(A, 32*N) == 16
        if c in B:
            assert A == [[32*t for t in r] for r in matrix_values(B[c], x, 39934)]
    print("Four wings", classes, "orbits,", 18**4, "words, 256 shifted matrices passed")

    def u_moves(w):
        e, c, a, b, (u, t), (v, s) = w
        yield c, e, a, b, (v, s), (u, t)
        yield e, c, b, a, (u, t), (v, s)
        yield e, c, a, b, (u[::-1], t), (v[::-1], s)
        yield BAR[e], BAR[c], BAR[a], BAR[b], (u, t), (v, s)

    check = Counter()
    ext = list(product(product(range(2), repeat=3), range(2)))
    for c, a, b, u, v in product(C, C, C, ext, ext):
        label = min(orbit((0, c, a, b, u, v), u_moves))
        check[letter(c, a, b), u] += 32*x[keys["U", label]]
    assert len(check) == len(cells) == 288 and cells == check
    print("U projections, all 288 raw cells passed")


def det(A):
    if len(A) == 1:
        return A[0][0]
    return sum(((-1)**j) * v * det([r[:j]+r[j+1:] for r in A[1:]])
               for j, v in enumerate(A[0]))


def histograms(keys, x, N, sq, csv_path):
    rows, counts, classes, totals = [], Counter(), {}, Counter()
    principal = [s for r in range(1,5) for s in combinations(C,r)]
    for g, h in product(HIST, repeat=2):
        A = [[x[keys[jkey(i, j, g, h)]] for j in C] for i in C]
        assert A == [list(c) for c in zip(*A)]
        for i, j in product(C, repeat=2):
            totals[i, j] += A[i][j]
        p, S, O = A[0][0], sum(A[0][1:]), sum(sum(r[1:]) for r in A[1:])
        minors = [det([[A[i][j] for j in s] for i in s]) for s in principal]
        delta = p*O-S*S
        binary, full = delta < 0, min(minors) < 0
        assert not binary or full
        counts[binary, full] += 1
        rep = jkey(0, 0, g, h)[1][-2:]
        assert classes.setdefault(rep, (binary, full)) == (binary, full)
        negative = next((s for s, d in zip(principal, minors) if d < 0), ())
        rows.append((g, h, p, S, O, delta, p-2*S+O, binary, full, negative,
                     minors[principal.index(negative)] if full else 0))
        if (g, h) == ((0, 1, 2, 0), (3, 0, 0, 0)):
            f = F(p-2*S+O, N)
            print("Example", g, h, "p, S, O numerators", p, S, O, "slack", f)
            assert f == F(-1227242678099967, 24000000000000000883) < 0
    assert all(totals[i, j] == sq[0, 0, i, j] for i, j in product(C, repeat=2))
    print("Histogram failures (binary,full)", counts, "classes", Counter(classes.values()))
    print("Orders of first negative principal minor", Counter(len(r[9]) for r in rows))
    assert counts == {(False, False): 122, (False, True): 228, (True, True): 50}
    assert sum(v[0] for v in classes.values()) == 14 and sum(v[1] for v in classes.values()) == 81
    assert sum(r[6] < 0 for r in rows) == 32
    g, h, *worst = min(rows, key=lambda r:r[5])
    assert (g, h) == ((0, 1, 2, 0), (3, 0, 0, 0))
    if csv_path:
        with csv_path.open("w", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(("g", "h", "p_num", "S_num", "O_num", "binary_det_num",
                             "direction_1_minus1_num", "binary_fails", "full_fails",
                             "first_negative_principal_indices", "minor_num"))
            writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    root = args.build.resolve()
    x = data(root, "further-point")
    system, B, M = assemble(root)
    N, slacks = linear(system, x, Y0)
    keys = system[0]
    sq, vacancy = square(system, x, N)
    scalars(keys, x, N, sq)
    cube(keys, x, N, sq, M)
    wings(keys, x, N, vacancy, B)
    histograms(keys, x, N, sq, args.csv)
    tighten(system, x, N, slacks)
    print("PASS")


if __name__ == "__main__":
    main()
