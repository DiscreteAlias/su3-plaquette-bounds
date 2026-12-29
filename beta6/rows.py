"""Reprice the chosen directions on the coupling-six probability tables.

Run as a separate interpreter so the two historical generators have isolated
module namespaces. The input gives column names and lower bounds on the directed gaps.
"""
from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(HERE), str(ROOT), str(ROOT / "beta64" / "src")]

import coef19
import graph19
from graph19 import read, tu
import newbase as nb
import rows26
import corners27
import off27
import patch28
import product28
import retained28
import occupied28
import union28
import triangle28
import rotate29
import monogamy29
import transmono29
import symmetric29
import conditional30
import heavy30
import gram30
import adjacent30
import leap30
import charged30
import defect30
import envelope30
import force31
import reserve31
import crossgeo31
import path31
import pathrp31
import swap31
import splice31
import bent31
import centergeo31
import envelope31
import fourarm32
import mode32
import retained32
import corner32
import multipath32

ROTATIONS = (rotate29, monogamy29, transmono29, symmetric29)
ARMS = (conditional30, heavy30, gram30, adjacent30)
PAIRS = (reserve31, crossgeo31, path31, pathrp31, swap31, splice31,
         bent31, centergeo31, envelope31)
LATER = PAIRS + (mode32, retained32, fourarm32, corner32)
EXCHANGE = (leap30, charged30)
EARLY = ROTATIONS + ARMS + EXCHANGE
GENERATORS = {m.__name__: m for m in EARLY + LATER + (force31, defect30, envelope30)}


class Tables:
    sq = nb.State.sq
    ge = nb.State.ge
    addplane = nb.State.addplane

    def __init__(self):
        self.k = {tu(key): i for i, key in enumerate(read("keys30"))}
        assert len(self.k) == 41924 and self.k["old", "one"] == 2889
        self.rows, self.tags = [], []
        nb.proved.setkeys(self.k)


def check_coefficients(directed):
    assert nb.B == coef19.B == 6
    assert nb.t[0] > F(".4225317396499834") and nb.t[1] < F(".4225317396499836")
    assert nb.t[0] < nb.t[1] and nb.tp[0] > 0
    assert nb.E[:3] == [0, 1, 1] and min(nb.E[3:]) > F(19, 10)
    assert nb.E[6] > F(299, 100)
    assert nb.t[1] < F(".438")
    assert 2 * nb.lam((2, 0))[1] < F(".308")
    assert 8 * nb.lam((1, 1))[1] / 3 < F(".485")
    assert nb.proved.alphas() == [nb.alpha(x) for x in nb.L[:6]]
    # spectrum() in the original checker bounds a_S/(3t)-1 from below.
    assert len(directed) == 6
    for a, b in zip(rows26.gaps[1:], directed, strict=True):
        assert 0 < a <= 3 * nb.t[0]**2 * F(b)
    assert min(rows26.gaps[1:]) == rotate29.G1
    assert tuple(rows26.gaps[:4]) == monogamy29.GAP
    heavy30.check_gaps()


def earlier(s):
    mixed = read("charges18c")
    assert len(mixed) == 437
    s.addplane(mixed)
    assert Counter(s.tags) == {"mixed": 437, "staples": 195}
    patch28.append(s)
    for name, modules in (("gena29", ROTATIONS[:3]), ("genb29", ROTATIONS),
                          ("prior30", ROTATIONS), ("gena30", ARMS)):
        plans = read(name)
        assert len(plans) == len(modules) + int(name == "genb29")
        for module, plan in zip(modules, plans):
            module.append(s, plan)
    for m in (*EXCHANGE, defect30, envelope30):
        m.append(s, read(m.__name__))
    envelope30.append(s, read("extrash30"))
    for m in EARLY:
        m.append(s, read("added31" + m.__name__))
    for name in ("axialh30", "axialwide31"):
        force31.append(s, read(name))
    for bundle in ("alpha32", "beta32", "gamma32"):
        for name, key in read(bundle):
            if name in {m.__name__ for m in EARLY + (force31,)}:
                GENERATORS[name].append(s, read(key))
    assert len(s.rows) == 32850


def crossings(s):
    corners27.attach(s, read("plana27"))
    corners27.attach(s, read("planb27"))
    off27.addoff(s, read("offb27"))
    product28.append_product(s)
    retained28.append(s)
    occupied28.append(s)
    occupied28.mixed(s)
    union28.append(s)
    triangle28.append(s)
    assert len(s.rows) == 32850 + 16023


def later(s):
    for m in PAIRS:
        m.append(s, read(m.__name__))
    for bundle in ("alpha32", "beta32", "gamma32"):
        for name, key in read(bundle):
            if name in {m.__name__ for m in LATER}:
                GENERATORS[name].append(s, read(key))
            if name == "multipath32":
                multipath32.append(s, [z for z in read(key) if z[-1] == 0])
    locations = list(rows26.locations())
    assert len(locations) == 480
    for tag in ("d26", "e26"):
        low, spatial = read("price" + tag)
        for num, mark, i, l, cost in low:
            assert 0 <= num < len(locations)
            s.ge("low26." + str(l), rows26.retained(s, locations[num], mark, i, l, cost))
        for num, i, j, z, c, prices in spatial:
            assert 0 <= num < len(locations)
            s.ge("turn26." + locations[num][0],
                 rows26.spatial(s, locations[num], i, j, z, c, prices))


def generate(source, output):
    keys, directed = json.loads(source.read_text())
    check_coefficients(directed)
    dst = {tu(key): i for i, key in enumerate(keys)}
    assert len(dst) == len(keys) == 44720
    s = Tables()
    earlier(s)
    crossings(s)
    later(s)
    assert len(s.rows) == 61153
    # The extra archive contains only integer/rational direction data. Use
    # the same allowlisted generators, coupling, keys and outward rounding.
    with ZipFile(HERE / "directions.zip") as z:
        plans = json.loads(z.read("plans.json"))
    for name, plan in plans:
        start = len(s.rows)
        GENERATORS[name].append(s, plan)
        assert len(s.rows) == start + len(plan)
    assert len(s.rows) == 61153 + 10836
    # The two systems number columns differently. Match exact names, including
    # the ordered exterior data. A missing key is a hard failure.
    index = {i: dst[key] for key, i in s.k.items() if key in dst}
    assert len(set(index.values())) == len(index)
    assert all(index[j] == j for j in range(7586))
    with output.open("w", encoding="utf-8") as f:
        for tag, row in zip(s.tags, s.rows, strict=True):
            pairs = [[index[j], v] for j, v in row.items()]
            f.write(json.dumps([tag, pairs], separators=(",", ":")) + "\n")
    print("Additional inequalities at six", len(s.rows))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Python assertions must be enabled")
    generate(Path(sys.argv[1]), Path(sys.argv[2]))
