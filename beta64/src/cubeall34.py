"""The six real trace populations charged jointly to each cube word."""
from functools import lru_cache
from itertools import permutations, product
from cube34 import orbits, bits, COST
import newbase as nb

@lru_cache(None)
def frames():
    edges = [(a,t) for a in range(3) for t in product(range(2),repeat=2)]
    out = []
    for v,flip in product(permutations(range(3)),product(range(2),repeat=3)):
        pm = []
        for a,t in edges:
            p = list(t)
            p.insert(a,0)
            b = v.index(a)
            pm.append(edges.index((b,tuple(p[v[i]]^flip[i] for i in range(3) if i!=b))))
        axis = pm[8]//4
        anchor = [pm[i] for i in (0,2,4,6)]
        def level(i):
            return edges[i][1][axis-int(i//4<axis)]
        k = level(pm[0])
        assert all(level(i)==k for i in anchor)
        out.append((2*axis+k,pm))
    assert all(sum(j==i for j,p in out)==8 for i in range(6))
    return out

@lru_cache(None)
def entries():
    groups = {}
    for w in orbits()[1]:
        lines = []
        for face,pm in frames():
            x = [w[j] for j in pm]
            if x[0]==x[2]==x[4]==x[6]:
                u,v = (8,9) if x[1]>=x[3] else (9,8)
                a,b = bits((x[5],x[u],x[v])),bits((x[7],x[u+2],x[v+2]))
                lines.append((face,x[0],x[1]+x[3],a,b))
        groups[w] = lines
    return groups

def cap(positive):
    # Integer upper enclosure of the comparison norm via all principal minors.
    u,v,w = [sum(positive[i:i+2]) for i in (0,2,4)]
    lo,hi = max(u,v,w)-1,u+v+w
    while hi>lo+1:
        x = (lo+hi)//2
        a,b,c = x-u,x-v,x-w
        ok = min(324*a*b-u*v,324*a*c-u*w,324*b*c-v*w)>=0
        if ok and 5832*a*b*c>=18*(a*v*w+b*u*w+c*u*v)+2*u*v*w:
            hi = x
        else:
            lo = x
    return hi

def row(s,rec):
    assert len(rec)==3
    H = []
    for group in rec:
        assert len(group)<=8
        assert all(len(v)==8 and all(type(t) is int for t in v) for v in group)
        H.append([[sum(v[a]*v[b] for v in group) for b in range(8)] for a in range(8)])
    r = {}
    for w,lines in entries().items():
        vac = 0
        out = [0]*6
        for j,t,d,a,b in lines:
            h = H[d][a][b]
            if t:
                out[j] += h
            else:
                vac += h
        u = cap([max(0,p) for p in out])
        r[s.k['cube',w]] = COST.denominator*u-COST.numerator*vac
    return nb.norm(r)

def append(s,plan):
    for rec in plan:
        r = row(s,rec)
        assert r
        s.ge('cubeall34',r)

def strictness(s,plan):
    """Separate the joint charge from all individual G and Y tests."""
    assert plan[0]==[[[1]*8] for i in range(3)]
    assert 5**4*COST.denominator>8**4*COST.numerator
    product_mass = {s.k['cube',w]:n*5**sum(w)*8**(12-sum(w))
                    for w,n in orbits()[1].items()}
    assert sum(product_mass.values())==13**12
    a = row(s,plan[0])
    residual = sum(z*product_mass[j] for j,z in a.items())
    assert residual<0
    return residual
