"""Compare 195 beta-six rows against an independent Haar-moment calculation."""
from pathlib import Path
from fractions import Fraction as F
from itertools import permutations, product, combinations_with_replacement as multisets
from collections import Counter
from functools import cache
from math import factorial, ceil
import json, sys

if not __debug__: raise RuntimeError("Enable assertions")
bundle = Path(__file__).resolve().parent
bar=(0,2,1,4,3,5,6)
chans=(1,3,5)


def fierz():
    # Each generator is i^phase * integer matrix / sqrt(norm).
    basis=[]
    for a in range(3):
        for b in range(a):
            basis.extend([(0,{(a,b):1,(b,a):-1},2),(1,{(a,b):1,(b,a):1},2)])
    basis.extend([(1,{(0,0):1,(1,1):-1},2),(1,{(0,0):1,(1,1):1,(2,2):-2},6)])
    def pair(i,j,k,l):
        return sum(F((-1)**phase*m.get((i,j),0)*m.get((k,l),0),d) for phase,m,d in basis)
    for i,j,k,l in product(range(3),repeat=4):
        assert pair(i,j,k,l)==F(int(i==j and k==l),3)-int(i==l and j==k)
    for i,k in product(range(3),repeat=2):
        assert sum(pair(i,j,j,k)for j in range(3))==-F(8,3)*int(i==k)
    print("Fierz tensor 81/81 and fundamental Casimir 8/3 PASS")

def geometry(L):
    # Directed edges represented by ordered endpoints. Faces are 4-cycles.
    origin=(0,0,0,0)
    def neighbor(z,a,s=1):
        w=list(z)
        w[a]=(w[a]+s)%L
        return tuple(w)
    time=neighbor(origin,3)
    def reflect(z):return ((-z[0])%L,)+z[1:]
    staples=[(origin,neighbor(origin,a,s),neighbor(time,a,s),time)
             for a in range(3) for s in (1,-1)]
    assert all(tuple(map(reflect,w))==staples[(1-i if i<2 else i)]for i,w in enumerate(staples))
    assert len({frozenset(e)for w in staples for e in zip(w,w[1:])})==18
    star=set()
    halves=[set(range(L//2+1)),{0,*range(L//2,L)}]
    census=Counter()
    for z in product(range(L),repeat=4):
        for a in range(4):
            for b in range(a):
                f=(z,neighbor(z,a),neighbor(neighbor(z,a),b),neighbor(z,b))
                if origin in f and time in f:star.add(frozenset(f))
                h=tuple(k for k,p in enumerate(halves)if all(u[0] in p for u in f))
                assert h
                census[h]+=1
    assert star==set(map(frozenset,staples)) and len(star)==6
    assert census[(0,)]==census[(1,)] and census[(0,1)]==6*L**3
    print("L",L,"fixed faces",census[(0,1)],"per open half",census[(0,)],"star",len(star))

# Torus evaluation. Coordinates are the first two integer exponents after
# z3=(z1*z2)^(-1). Weyl integration uses the full |Vandermonde|^2/6.
def conv(a,b):
    out=Counter()
    for (x,y),m in a.items():
        for (u,v),n in b.items():
            out[x+u,y+v]+=m*n
    return {k:v for k,v in out.items() if v}
def conjugate(a):return {(-x,-y):v for (x,y),v in a.items()}
def inner(a,b):return sum(m*b.get(k,0)for k,m in a.items())
def rotate(v):
    a,b,c=v
    return a-c,b-c
delta={rotate(t):(-1)**sum(x>y for i,x in enumerate(t) for y in t[i+1:]) for t in permutations((0,1,2))}
jac=conv(delta,conjugate(delta))
fund={rotate(v):1 for v in ((1,0,0),(0,1,0),(0,0,1))}
sext={rotate((x,y,2-x-y)):1 for x in range(3)for y in range(3-x)}
adj=conv(fund,conjugate(fund))
adj[0,0]-=1
chars=({(0,0):1},fund,conjugate(fund),sext,conjugate(sext),adj)
weights=[conv(jac,c) for c in chars]
assert [sum(c.values())for c in chars]==[1,3,3,6,6,8]
assert [[inner(c,d)for c in chars]for d in weights]==[[6*int(i==j)for i in range(6)]for j in range(6)]

@cache
def fused(v):
    if not v:return chars[0]
    return conv(fused(v[:-1]),chars[v[-1]])
def allowed(v):
    active=tuple(sorted(i for p in v for i in p if i))
    high=active.count(6)
    if high>=2:return True
    low=fused(tuple(i for i in active if i!=6))
    if not high:return inner(low,weights[0])>0
    # The low pieces span the entire tensor product iff dimensions agree.
    return sum(inner(low,w)*sum(c.values()) for c,w in zip(chars,weights))<6*sum(low.values())
def flip(v):return tuple(sorted(tuple(sorted((bar[a],bar[b])))for a,b in v))
def orbits():
    reps=[v for v in multisets(multisets(range(7),2),3)if v<=flip(v)and allowed(v)]
    assert len(reps)==1523
    return {v:4735+i for i,v in enumerate(reps)}

def coefficients(n=68):
    p={ (0,0):1 }
    h=Counter(fund)+Counter(conjugate(fund))
    series=[]
    for k in range(n+1):
        m=[inner(p,d) for d in weights]
        assert all(a>=0 and a%6==0 for a in m)
        series.append([a//6 for a in m])
        p=conv(p,h)
    intervals={}
    for beta in [F(6),F(32,5)]:
        tail=beta**(n+1)/factorial(n+1)/(1-beta/(n+2))
        raw=[sum(F(a,factorial(i))*(beta/6)**i for i,a in enumerate(u)) for u in zip(*series)]
        c=raw[0]
        vals=[(a/(c+tail),(a+tail)/c) for a in raw]
        intervals[beta]=vals
        print("beta",str(beta),"alpha(3,6,8)",*(format(float(vals[j][0]),'.15g')for j in chans))
    return intervals

def unique(v):
    pairs=tuple(sorted(tuple(sorted(p))for p in zip(v[::2],v[1::2])))
    return min(pairs,flip(pairs))
def lookup(v):
    return keys[unique(v)],mult[unique(v)]
def selected(j):
    return [lookup(v)for v in ((0,)*6,(j,bar[j],0,0,0,0),(j,0,bar[j],0,0,0))]
def diagnostics():
    z = json.loads((bundle / 'data' / 'point15z-prefix.json').read_bytes())
    assert sum(z[i]for i in keys.values())==z[2889]>0
    for j in chans:
        terms=selected(j)
        assert [n for k,n in terms]==([1,6,24] if j!=5 else [1,3,12])
        v,o,a=[F(z[k],n*z[2889])for k,n in terms]
        assert min(v,o,a)>0
        low,high=[4*a*a/(o*(c*c*v+o+2*a)) for c in alphas[6][j][::-1]]
        assert (high<1 if j!=5 else F("156.0635")<low<=high<F("156.0645"))
        assert high-low < F(1,10**34)
        print("15z",j,terms,"ratio",format(float(low),'.15g'))
        if j==5:
            t=F(1,10000)
            shortfall=(1+4*t*t)*o+(8*t*t-8*t)*a+4*t*t*alphas[6][j][1]**2*v
            assert shortfall < -F('0.00000010367')
            print('adjoint trial t',str(t),'upper quadratic',float(shortfall))
            print('adjoint minimizing t approx',float(a/(alphas[6][j][1]**2*v+o+2*a)))
def compare():
    sys.path.insert(0,str(bundle))
    import proved, sd18
    proved.setkeys({('vertex',v):k for v,k in keys.items()})
    for j in chans:
        a,b=proved.alphas()[j]
        l,u=alphas[6][j]
        assert a<=l<=u<=b
    # 10^(n/10) rounds to p iff (2p-1)^10 <= 2^10*10^n < (2p+1)^10.
    specs=sd18.sdspec()
    assert len(specs)==len(set(specs))==195
    for j in chans:
        nums=[p for k,p,d in specs if k==j and d==10**7]
        assert len(nums)==65
        assert all(any((2*p-1)**10<=1024*10**n<(2*p+1)**10 for p in nums)for n in range(68))
    misses=[]
    for j,p,d in specs:
        t=F(p,d)
        actual=sd18.sdrow(j,p,d)
        coefs=(4*t*t*alphas[6][j][1]**2,1+4*t*t,8*t*(t-1))
        exact={k:ceil(c*10**12/n)for (k,n),c in zip(selected(j),coefs)if c}
        assert actual==exact
        k,_=selected(j)[0]
        misses.append(actual[k]<10**12*4*t*t*alphas[F(32,5)][j][0]**2)
    assert sum(misses)==179
    print("Rounded coefficients at 6 PASS",len(specs),"understated vacuum coefficients if reused at 6.4",sum(misses))
if __name__=='__main__':
    fierz()
    for L in [4,6,8]:geometry(L)
    alphas=coefficients()
    keys=orbits()
    mult=Counter(map(unique,product(range(7),repeat=6)))
    diagnostics()
    compare()
