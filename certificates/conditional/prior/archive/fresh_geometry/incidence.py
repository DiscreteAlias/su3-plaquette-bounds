#!/usr/bin/env python3
"""Geometry and low-charge audit. Python 3.10+, standard library only.

Run 'python3 -B incidence.py ../deeper/reviewed/src' or point the argument
to the unzipped Adjacent archive's src directory. The sole archive entry
point used is extend.run, to read the claims under test. No archived
orbit, tensor product, transfer, or incidence functions generate predictions.
"""
from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction as Q
from itertools import product, combinations_with_replacement, permutations
from math import factorial, gcd
from pathlib import Path
import sys

def require(ok, what):
    if not ok:
        raise ArithmeticError(what)

P = product
bits = (0,1)
labels = tuple(range(7))
rev = (0,2,1,4,3,5,6)
dual4 = (0,2,1,3,4)
perms = tuple(permutations(range(3)))
frames = tuple(P(perms, P((1,-1),repeat=3)))
def cl(t):
    return 0 if t==0 else 1 if t<3 else 2
def act(x):
    return int(bool(x))
def nd(a):
    return (a[0],a[2],a[1],a[3])
def mu(e,c,a,b,k):
    return min((f[e],f[c],f[x],f[y],k)
               for f in (labels,rev) for x,y in ((a,b),(b,a)))
def near(e,c,t,g):
    return ('near', min((e,c,t,g),(dual4[e],dual4[c],dual4[t],nd(g))))
def bridge(e,c,t,k,l):
    return ('bridge',min((f[u],f[v],f[t],i,j)
             for f in (labels,dual4) for u,v,i,j in ((e,c,k,l),(c,e,l,k))))
def shared(m,c,s,u,v):
    return ('shared',min((a,b,s,x[::q],y[::q])
            for a,b,x,y in ((m,c,u,v),(c,m,v,u)) for q in (1,-1)))
def counts(n,r):
    for x in combinations_with_replacement(range(r),n):
        yield tuple(x.count(i) for i in range(r))

# SU(3) characters on diag(z1,z2,1/(z1*z2)), represented as finite sums.
def times(p,q):
    h=Counter()
    for (i,j),w in p.items():
        for (a,b),v in q.items():
            h[i+a,j+b]+=w*v
    return h
I = Counter({(0,0):1})
F = Counter([(1,0),(0,1),(-1,-1)])
G = Counter([(-1,0),(0,-1),(1,1)])
chars = (I,F,G,times(F,F)-G,times(G,G)-F,times(F,G)-I)
def sign(p):
    return (-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])
def coords(t):
    return t[0]-t[2],t[1]-t[2]
rho = (1,0,-1)
denom = [(coords([a-b for a,b in zip(rho,z)]),-sign(z)) for z in permutations(rho)]
def multiplicity(poly,p=0,q=0):
    # [z^(lambda+rho)] P * A_rho. rho is descending, hence -sign(z).
    return sum(s*poly[p+q+x,q+y] for (x,y),s in denom)
@cache
def support(ts):
    if ts.count(6)>=2:
        return True
    if 6 in ts:
        # The sum of highest weights occurs, and maximizes Dynkin degree.
        return sum(cl(t) for t in ts if t!=6)>=3
    p=I
    for t in ts:
        p=times(p,chars[t])
    val=multiplicity(p)
    require(val>=0,'negative character multiplicity')
    return val>0

# Direct torus coefficients instead of a fundamental fusion walk.
def charge(n=48):
    reps=[(i,d-i) for d in range(6) for i in range(d+1)]
    a,b=Counter(),Counter()
    p=I
    for m in range(n+1):
        for r in reps:
            val=Q(multiplicity(p,*r), factorial(m))
            require(val>=0,('weight multiplicity',m,r))
            a[r]+=val
            b[r]+=m*val
        p=times(p,F+G)
    rem=Q(6**(n+1),factorial(n+1))
    ra=rem/(1-Q(6,n+2))
    rb=(n+1)*rem/(1-Q(6,n+1))
    vac=(0,0)
    f=(1,0)
    t0=a[f]/(3*(a[vac]+ra))
    t1=(a[f]+ra)/(3*a[vac])
    v0=lambda r:b[r]/(a[r]+ra)
    v1=lambda r:(b[r]+rb)/a[r]
    d0,d1=v0(f)-6*t1,v1(f)-6*t0
    require(Q('.4225317396')<t0<t1<Q('.4225317397'),'t')
    require(Q('.1535517389')<d0/6<d1/6<Q('.1535517390'),'delta')
    low={r:(v0(r)-6*t1)/d1 for r in reps if sum(r)>=2}
    for r,value in low.items():
        require(value>Q(29921 if sum(r)>=3 else 19436 if r==(1,1) else 20921,10000),('charge floor',r))
    require((6-6*t1)/d1>Q('2.9921'),'uniform degree-six tail')
    print('Charges from torus coefficients, lower enclosures truncated to 10 decimals')
    for d in range(2,6):
        print(' degree',d,'min',int(min(z for r,z in low.items() if sum(r)==d)*10**10)/10**10)
    print(' degree >=6',int((6-6*t1)/d1*10**10)/10**10)

# Geometry represented solely by unordered pairs of geometric vertices.
O=(0,0,0)
def add(p,d):
    return tuple(a+b for a,b in zip(p,d))
def neg(p):
    return tuple(-x for x in p)
def edge(p,q):
    return tuple(sorted((p,q)))
X,Y,Z=[tuple(int(j==i) for i in range(3)) for j in range(3)]
def triple(p,x,d):
    q=add(p,x)
    return (edge(add(p,d),add(q,d)),edge(q,add(q,d)),edge(p,add(p,d)))
def word(p,x,dirs):
    return tuple(e for d in dirs for e in triple(p,x,d))
def wing_group():
    result=[]
    ref=word(O,X,(Y,Z,neg(Y),neg(Z)))
    for y,z in ((Y,Z),(Z,Y)):
        for y1,z1 in P((y,neg(y)),(z,neg(z))):
            for p,x in ((O,X),(X,neg(X))):
                result.append(tuple(ref.index(e) for e in word(p,x,(y1,z1,neg(y1),neg(z1)))))
    return result
def wing(w):
    return (w[:3],w[3:6],w[6:9],w[9:12])
def cube_group():
    ref=sorted([edge(p,add(p,d)) for p in P(bits,repeat=3)
                for i,d in enumerate((X,Y,Z)) if p[i]==0],
               key=lambda e:(tuple(b-a for a,b in zip(*e)).index(1),e[0]))
    # Edge order is axis first, then lexicographic lower vertex.
    face=word(O,X,(Y,Z))
    couple=tuple(ref.index(e) for e in face)
    corners=tuple(ref.index(edge(q,add(q,X))) for q in (O,Y,Z,add(Y,Z)))
    result=[]
    for axes,sgn in frames:
        def move(p):
            return tuple(p[i] if s>0 else 1-p[i] for i,s in zip(axes,sgn))
        result.append(tuple(ref.index(edge(move(p),move(q))) for p,q in ref))
    return result,couple,corners
def orbits(group):
    require(len(set(group))==len(group),'group repetitions')
    seen=set()
    for v in P(bits,repeat=12):
        if v in seen:continue
        arr=[tuple(v[i] for i in pi) for pi in group]
        require(min(arr)==v,'orbit representative')
        seen.update(arr)
        yield v,arr
    require(len(seen)==4096,'incomplete symmetry quotient')

def primitive(d):
    nz=sorted((j,x) for j,x in d.items() if x)
    if not nz:return ()
    gg=gcd(*(v for j,v in nz))*(1 if nz[0][1]>0 else -1)
    return tuple((j,x//gg) for j,x in nz)
def vertex_key(z):
    return min(tuple(sorted(tuple(sorted((s[a],s[b]))) for a,b in z)) for s in (labels,rev))

def predict(keys):
    # Multiply all event probabilities by 96, a common group denominator.
    block=defaultdict(Counter)
    used=set()
    def term(t,x,num=96):
        used.add(x)
        block[t][keys[x]]+=num
    for e,c,a,b,k in P(labels,labels,labels,labels,range(4)):
        q=mu(e,c,a,b,k)
        term(('ws',cl(e),act(c),act(a),act(b),k),q,-96)
        term(('corner',e,b),q,-96)
        leg=(0 if a==b==0 else 1 if a==b==1 else 2 if a==b==2
             else 3 if a*b==0 else 4)
        term(('nearmarg',min(e,3),min(c,3),min(3,leg),k),q,-96)
        term(('bridgemarg',min(e,3),min(c,3),leg,k),q,-96)
    for g in counts(4,8):
        term(('count',(g[0],g[1]+g[6],g[2]+g[7],*g[3:6])),('cnt',g))
    wing_status={(0,0):0,(0,1):1,(1,0):2,(0,2):3,(1,1):4,(1,2):5}
    for p,arr in orbits(wing_group()):
        for f in range(3):
            q=('wing',f,wing(p))
            m=act(f)
            if f==0:
                h=Counter(wing_status[c,a+b] for c,a,b in wing(p))
                term(('count',tuple(h[i] for i in range(6))),q,-96)
            for w in arr:
                t0,t1,t2,t3=wing(w)
                c,a,b=t0
                u=(t1[0],t2[0],t3[0])
                term(('ws',f,c,a,b,3-sum(u)),q,6)
                t=t1[2]+t3[2]
                term(('swap',m,c,a,b,t),q,6)
                term(('swap',b,a,c,m,t),q,-6)
                term(('start',f,tuple(sorted((b+t2[2],t)))),q,6)
                term(('faces',m,t0,t1),q,6)
                term(('bent',m,c,a+b,u),q,-6)
    group,inds,corners=cube_group()
    for p,arr in orbits(group):
        q=('cube',p)
        for v in arr:
            m,c,r,z=(v[i] for i in corners)
            y1,y2,y3,z1,z2,z3=(v[i] for i in inds)
            term(('faces',m,(y1,y2,y3),(z1,z2,z3)),q,-2)
            term(('cube4',m,c,y2+y3,r,z),q,-2)
    pairs=tuple(combinations_with_replacement(labels,2))
    for z in combinations_with_replacement(pairs,3):
        if z!=vertex_key(z):continue
        if not support(tuple(sorted(a for t in z for a in t))):continue
        q=('vertex',z)
        for axes,sgn in frames:
            i,j,h=axes
            totals=tuple(sorted(sum(map(act,z[d])) for d in (j,h)))
            for fn in (labels,rev):
                e=fn[z[i][int(sgn[0]<0)]]
                y=fn[z[j][int(sgn[1]<0)]]
                term(('start',cl(e),totals),q,-1)
                term(('corner',e,rev[y]),q,1)
    for e,c,g in P(range(4),range(4),counts(3,4)):
        h=list(g)
        h[c]+=1
        term(('choose',e,c,g),('hist',e if e!=3 else 5,tuple(h)),-96*h[c])
        for t in range(4):
            q=near(e,c,t,g)
            term(('choose',e,c,g),q,4*96)
            term(('nearmarg',e,c,t,g[0]),q)
    for e,c,t,k,l in P(range(4),range(4),range(5),range(4),range(4)):
        q=bridge(e,c,t,k,l)
        s=(0,2,2,1,2)[t]
        term(('bridgemarg',e,c,t,k),q)
        term(('counts',act(e),act(c),s,k,l),q,-96)
    for m,c,s,u,v in P(bits,bits,range(3),P(bits,repeat=3),P(bits,repeat=3)):
        q=shared(m,c,s,u,v)
        term(('bent',m,c,s,u),q)
        term(('counts',m,c,s,u.count(0),v.count(0)),q)
        term(('cube4',m,c,s,u[0],v[0]),q)
    want={k for k in keys if k[0] in {'wing','cube','vertex','near','bridge','shared','cnt','hist'} or len(k)==5}
    require(used==want,('key mismatch',len(used-want),len(want-used)))
    print('Rebuilt keys',dict(Counter(k[0] if len(k)!=5 else 'square' for k in used)))
    rows=Counter()
    ct=Counter()
    for q,d in block.items():
        row=primitive(d)
        if row:
            rows[row]+=1
            ct[q[0]]+=1
    print('Rebuilt new nonzero equations',sum(ct.values()),dict(ct))
    g=Counter({keys['cnt',(3,0,0,0,0,0,1,0)]:-1})
    for h,c,a,k in P(range(3,7),labels,labels,range(4)):
        g[keys[mu(h,c,a,h,k)]]+=8
    return rows,g

def main():
    charge()
    path=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'deeper/reviewed/src').resolve()
    sys.path.insert(0,str(path))
    from extend import run
    keys,eq,ge,_,_,names=run('bgcshrpwf')
    rows,gauss=predict(keys)
    claim=Counter(primitive(r) for r in eq[689:])
    require(rows==claim,('mismatch',len(rows-claim),len(claim-rows)))
    require(names.count('GaussPair')==1 and gauss==ge[names.index('GaussPair')],'Gauss row')
    print('PASS all 1,685 new homogeneous equations as an exact multiset, and the signed Gauss continuation inequality')
if __name__=='__main__':
    main()
