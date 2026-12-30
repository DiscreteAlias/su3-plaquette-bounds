"""Check joint complex moment representations of full rational lattice assignments."""
from copy import copy
from fractions import Fraction as Q
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit('Enable assertions.')
if __name__=='__main__':
    sys.path.insert(0,str(Path(__file__).resolve().parent))

import tensor39
from graph19 import read
import benchmark36 as bm

POINTS = [
    ('firstcap39', 4973387634236, '0.50902973517624'),
    ('ceiling39', 4401277242726, '0.50902972316420'),
]
UPPER = Q('0.50837545249615')


def blend():
    from math import gcd
    x=read('ceiling39')[0]
    z=read('point38')
    a,b=x[2889],z[2889]
    raw=[9*b*u+a*v for u,v in zip(x,z,strict=True)]
    h=gcd(*raw)
    return [j//h for j in raw]


def mixed_measure(keys):
    x=blend()
    assert sum(x[4735:6258])==x[2889]
    assert tensor39.verify(keys,x[4735:6258],read('blend39'))==4424314483210
    print('One-tenth mixture matches every complex entry PASS',flush=True)
    return x


def measure(keys,tag,guard):
    x,W = read(tag)
    assert len(x)==46052 and all(type(v) is int and v>=0 for v in x)
    assert keys['old','one']==2889 and x[2889]>0
    assert {j for k,j in keys.items() if k[0]=='vertex'}==set(range(4735,6258))
    # Derive the entire target from this very point. There is no separate input p.
    p=x[4735:6258]
    assert sum(p)==x[2889]
    assert tensor39.verify(keys,p,W)==guard
    print(tag,'all 5868 entries matched by one matrix measure PASS',flush=True)
    return x


def check(s):
    assert len(s.rows)>=171154
    base=copy(s)
    base.rows=s.rows[:bm.COUNT]
    base.tags=s.tags[:bm.COUNT]
    last=Q('0.52776954201452')
    for tag,guard,ceiling in POINTS:
        x=measure(s.k,tag,guard)
        tight,y,score=bm.linear(base,x)
        assert tight==460 and 0<y<1
        assert all(bm.dot(r,x)>=0 for r in s.rows[bm.COUNT:])
        assert all(bm.dot(r,x)>0 for r in s.rows[bm.COUNT:171154])
        assert score<Q(ceiling)<last
        assert int(score*10**14)+1==Q(ceiling)*10**14
        last=Q(ceiling)
        print(tag,'all lattice constraints PASS, score below',ceiling,flush=True)
    x=mixed_measure(s.k)
    tight,y,score=bm.linear(base,x)
    assert tight==460 and 0<y<1
    assert all(bm.dot(r,x)>=0 for r in s.rows[bm.COUNT:])
    assert all(bm.dot(r,x)>0 for r in s.rows[bm.COUNT:171154])
    assert score<UPPER<last
    assert int(score*10**14)+1==UPPER*10**14
    print('blend39 all lattice constraints PASS, score below 0.50837545249615',flush=True)


def bracket(floors):
    import upper38
    a,b=floors['full38'],floors['edge39']
    assert a<upper38.UPPER<b<UPPER
    assert b-upper38.UPPER==Q('0.00000139201631')
    assert UPPER-a==Q('0.00589018039490')
    assert Q('0.52776954201452')-UPPER==Q('0.01939408951837')
    print('0.50248840850002 < complex four-face minimum < 0.50837545249615 PASS',flush=True)


if __name__=='__main__':
    from check_path31 import Quick
    keys=Quick().k
    for tag,guard,_ in POINTS:
        measure(keys,tag,guard)
    mixed_measure(keys)
