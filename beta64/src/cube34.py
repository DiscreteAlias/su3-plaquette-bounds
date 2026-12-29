"""Conditional reflection and face insertion on all twelve cube links."""
from functools import lru_cache
from itertools import product, permutations
from fractions import Fraction as Q
import newbase as nb

@lru_cache(None)
def orbits():
    # Edges ordered as in the inherited binary cube projection.
    edges = [(a,t) for a in range(3) for t in product(range(2),repeat=2)]
    perms = []
    for v,flip in product(permutations(range(3)),product(range(2),repeat=3)):
        perm = []
        for a,t in edges:
            p = list(t)
            p.insert(a,0)
            b = v.index(a)
            perm.append(edges.index((b,tuple(p[v[i]]^flip[i] for i in range(3) if i!=b))))
        perms.append(perm)
    seen = set()
    orb = {}
    spans = {}
    for w in product(range(2),repeat=12):
        if w in seen:
            continue
        words = sorted({tuple(w[i] for i in perm) for perm in perms})
        for x in words:
            orb[x] = w
        spans[w] = len(words)
        seen.update(words)
    assert len(spans) == 144 and len(orb) == 4096
    return orb, spans

def bits(x):
    return sum(t<<i for i,t in enumerate(x))

@lru_cache(None)
def entries():
    orb,spans = orbits()
    groups = {}
    for x,w in orb.items():
        m = 48//spans[w]
        d = bits(x[:4])
        a,b = bits(x[4:6]+x[8:10]),bits(x[6:8]+x[10:12])
        groups.setdefault(('G',d),[]).append((w,m,a,b,None))
        if x[0]==x[2]==x[4]==x[6]:
            d = bits((x[1],x[3]))
            a,b = bits(x[5:6]+x[8:10]),bits(x[7:8]+x[10:12])
            groups.setdefault(('Y',d),[]).append((w,m,a,b,x[0]))
    return groups

COST = nb.floor(18*nb.t[0]**6,10**15)

def row(s,rec):
    name,d,v = rec
    assert name in ('G','Y') and type(d) is int
    assert len(v)==(16 if name=='G' else 8)
    assert all(type(i) is int for i in v)
    p,q = COST.numerator,COST.denominator
    out = {}
    for w,m,a,b,t in entries()[name,d]:
        j = s.k['cube',w]
        u = m*v[a]*v[b]
        z = u if t is None else (max(u,0)*q if t else -p*u)
        out[j] = out.get(j,0)+z
    return nb.norm(out)

def append(s,plan):
    for rec in plan:
        r = row(s,rec)
        assert r
        s.ge('cube34.'+rec[0],r)

def exclusion(s,plan,proof,z):
    """Eliminate every one of the cube probabilities at the archived point."""
    from collections import Counter
    out = Counter()
    pos,free = proof
    assert len(pos)==3 and len(free)==42
    for i,m in pos:
        assert plan[i][0]=='Y' and type(m) is int and m>0
        for k,q in row(s,plan[i]).items():
            out[k] += m*q
    for i,m in free:
        assert type(m) is int
        for k,q in s.eq[i].items():
            out[k] += m*q
    keys = list(s.k)
    assert all(s.k[k]==i for i,k in enumerate(keys))
    cube = [j for j,k in enumerate(keys) if k[0]=='cube']
    assert len(cube)==144 and max(out[j] for j in cube)<0
    projected = {j:q for j,q in out.items() if q and keys[j][0]!='cube'}
    assert {keys[j][0] for j in projected} == {'wing','shared'}
    assert sum(q*z[j] for j,q in projected.items())<0
    return projected
