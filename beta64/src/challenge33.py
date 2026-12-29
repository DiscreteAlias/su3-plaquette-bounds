"""Exact repricing at 32/5 and exclusions of the original four-path witness."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from graph19 import read
import newbase, minors33
import adjacent30, charged30, defect30, fourarm32, gram30, heavy30, leap30
import mode32, monogamy29, retained32, rotate29, splice31, swap31, symmetric29
import transmono29, multipath32, outer32, tensor32
import corner33, forward33, matrix33, pooled33, translated33, transport33

BASE = 131138
END = 160801
ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'beta6' / 'directions.zip'
SOURCE_DIGEST = 'bf65f6bfd50d7bd63cee5dd9ed70978f824ca90feadc5ada34808fca22d8a890'
FAMILIES = (adjacent30, charged30, defect30, fourarm32, gram30, heavy30,
            leap30, mode32, monogamy29, retained32, rotate29, splice31, swap31,
            symmetric29, transmono29)
OTHER = (corner33, forward33, pooled33, matrix33, multipath32, translated33)
GENERATORS = {m.__name__: m for m in FAMILIES + OTHER}


def plans_at_six():
    assert sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_DIGEST
    with ZipFile(SOURCE) as z:
        data = json.loads(z.read('plans.json'))
    assert sum(len(block) for _, block in data) == 10836
    assert {name for name, _ in data} == {m.__name__ for m in FAMILIES}
    return data


def blocks(s, data, transfer=False):
    repairs = Counter()
    for name, plan in data:
        start = len(s.rows)
        if transfer and name in ('charged30', 'splice31', 'leap30'):
            before = [json.dumps(item) for item in plan]
            transport33.adapt(name, plan)
            repairs[name] += sum(json.dumps(item) != was
                                 for item, was in zip(plan, before, strict=True))
        GENERATORS[name].append(s, plan)
        assert len(s.rows) == start + len(plan), name
    if transfer:
        assert repairs == {'charged30': 385, 'leap30': 979, 'splice31': 556}
        print('Directions with adjusted matrix prices', sorted(repairs.items()), flush=True)


def pair(row, z):
    return sum(a*z[j] for j, a in row.items())


def audit(s, start, z, seen, size, failures, measured):
    assert len(s.rows) == len(s.tags) == start + size
    bad = fixed = 0
    for row in s.rows[start:]:
        assert row and all(type(a) is int and type(j) is int and 0 <= j < len(z)
                           for j, a in row.items())
        key = tuple(sorted(row.items()))
        assert key not in seen
        seen.add(key)
        if pair(row, z) < 0:
            bad += 1
            fixed += int(max(row) < 41924)
    assert (bad, fixed) == (failures, measured)
    print('Added, violated, violated without exchange columns', size, bad, fixed, flush=True)


def append(s):
    assert newbase.B == Fraction(32, 5)
    assert len(s.rows) == BASE and (len(s.k), len(s.eq)) == (46052, 10570)
    assert all((j < 41924) == (key[0] != 'exchange31') for key, j in s.k.items())
    z = read('witouter32')
    assert len(z) == len(s.k) and Fraction(z[s.y], z[s.one]) == Fraction(
        9611997732409174399451071031, 24000000000000050559000000000)
    seen = set()
    blocks(s, plans_at_six(), transfer=True)
    audit(s, BASE, z, seen, 10836, 378, 378)
    outer32.append(s, read('beyondpsd32'))
    audit(s, 141974, z, seen, 2, 2, 2)
    blocks(s, read('adaptive33'))
    audit(s, 141976, z, seen, 9410, 9410, 9410)
    blocks(s, read('joint33'))
    audit(s, 151386, z, seen, 2381, 2381, 2371)
    tensor32.append(s, read('skew33'))
    audit(s, 153767, z, seen, 7, 7, 4)
    assert len(seen) == 22636 and len(s.rows) == 153774
    blocks(s, read('follow33'))
    audit(s, 153774, z, seen, 5210, 301, 301)
    assert len(seen) == 27846 and len(s.rows) == 158984
    minors33.append(s)
    audit(s, 158984, z, seen, 830, 830, 830)
    assert len(seen) == 28676 and len(s.rows) == 159814
    minors33.projected(s, read('project33'))
    audit(s, 159814, z, seen, 987, 42, 42)
    assert len(seen) == 29663 and len(s.rows) == END
    duplicates = [i for i, r in enumerate(s.rows[:BASE]) if tuple(sorted(r.items())) in seen]
    assert duplicates == [35101, 64967, 116372]
    for i, j in zip(duplicates, (155784, 133212, 155941), strict=True):
        assert s.rows[i] == s.rows[j]
    row = s.rows[153767]
    a = sum(v*z[j] for j, v in row.items() if v > 0)
    b = -sum(v*z[j] for j, v in row.items() if v < 0)
    assert max(row) < 41924 and len(row) == 109 and 10000*b > 10586*a > 0
    assert Fraction(b-a, z[s.one]*max(map(abs, row.values()))) > Fraction('0.00146444')
    print('Repricing and assignment exclusions PASS', flush=True)
