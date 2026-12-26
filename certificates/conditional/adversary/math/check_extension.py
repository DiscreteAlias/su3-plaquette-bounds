"""Independent symbolic audit. Pass the directory containing upgrade.py."""
from cap_check import I,F,B,U,V,G,dim,Av,err,v0lo,grouped
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil,gcd
from pathlib import Path
from functools import lru_cache
import sys
if len(sys.argv)!=2: raise SystemExit('python3 -B check_extension.py <directory containing upgrade.py>')
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
import upgrade as imp
H=sorted(h for h in product(range(4),repeat=4) if sum(h)==3)
ex={'J':H,'seven':range(4)}
dual={'J':(0,2,1,3),'seven':(0,2,1,4,3,5,6)}
labels=[I,F,B,U,V,G]
def key(tag,i,j,a,b,g,h):
    d=dual[tag]
    ch=lambda g:(g[0],g[2],g[1],g[3]) if tag=='J' else g
    out=[]
    for e,c,q,t in [(i,j,g,h),(j,i,h,g)]:
        for l,r in [(a,b),(b,a)]:
            out.extend([(e,c,l,r,q,t),(d[e],d[c],d[l],d[r],ch(q),ch(t))])
    return tag,min(out)
keys={}
for tag,E in ex.items():
    for g,h in product(E,repeat=2):
        for i,j,a,b in product(range(len(dual[tag])),repeat=4):
            keys.setdefault(key(tag,i,j,a,b,g,h),len(keys))
assert len(keys)==16424+6028
def idx(*a):return keys[key(*a)]
def makecell(a,b):
    k=('M',a,b)
    keys[k]=len(keys)
    return {keys[k]:1}
M=[[makecell(a,b)for b in range(4)]for a in range(4)]
eq=[];ineq=[];d=keys,eq,ineq,None,None,[]
tab=imp.buildtables(d)
hist=imp.capcols(d,[M],tab)
def normalized(v):
    n=gcd(*v.values())
    return {j:w//n for j,w in v.items() if w}
def ids(g,h):
    p=idx('J',0,0,0,0,g,h)
    return p,keys['DC',0,p],keys['DC',1,p]
orbs=set(ids(g,h) for g,h in product(H,repeat=2))
assert len(orbs)==119
assert {tuple(sorted(t.items())) for t in ineq}=={tuple(sorted({p:1,f:-1,b:-1}.items()))for p,f,b in orbs}
for kind,leg in enumerate([(1,2),(3,)]):
    row=Counter(ids(g,h)[1+kind]for g,h in product(H,repeat=2))
    row.subtract(keys['M',i,j] for i in leg for j in range(4))
    assert normalized(row)==eq[kind]
def actualcap(tag,g,h,kind):
    if tag=='J':return Counter({ids(g,h)[1+kind]:1})
    return Counter(ids(u,v)[1+kind]for u,v in product(H,repeat=2) if (u[0],v[0])==(g,h))
@lru_cache(None)
def directs(tag,i,sign):
    p,q=labels[i][::sign]
    dest=[]
    for j in [(p+1,q),(p-1,q+1),(p,q-1)]:
        if min(j)<0:continue
        j=j[::sign]
        cost=Q(dim(j)**2,3*dim(labels[i])**2)
        if j!=labels[i][::-1]:cost*=(Av[labels[i]]+err)/Av[j]
        c=labels.index(j) if j in labels else 6
        dest.append((min(c,len(dual[tag])-1),Q(ceil(cost*10**7),10**7)))
    return dest
def split(a,b,n):
    k=Q(n,1000)
    if a==0:return Q(0),k,-k/(4*(1-k))
    r=a*k/(1-k)
    return a*k,b*r/(b+r),-r*r/(4*(a+r))
sets=[(Q('.2965'),Q('.5935')),(Q('.3634'),Q('.7063')),(Q(1),Q(1)),(Q(0),Q(1))]
for ts,(a,b) in zip(((F,),(F,B)),sets):
    z,w=grouped(ts)
    assert z>a and w>b
assert 9*(v0lo(F)/3)**6>Q('.05121516') and 6*(v0lo(F)/3)**2>Q('1.071198')
for kind,(a,b) in enumerate(sets):
    for n in range(1000):
        assert imp.at(n,kind)==split(a,b,n)
count=0
matrices=imp.signedkeys(keys)
for tag,E in ex.items():
    N=len(dual[tag])
    for z,(i,j,g,h) in enumerate(product(range(N-1),range(N-1),E,E)):
        def v(a,b):return idx(tag,i,j,a,b,g,h)
        p=v(0,0)
        f=Counter(v(a,0) for a in range(1,3))
        hi=Counter(v(a,0) for a in range(3,N))
        o=Counter(v(a,b) for a,b in product(range(1,N),repeat=2))
        assert (i,j,p,f,hi,o)==tab[tag][z][:6]
        if i==j==0:
            fc,hc=actualcap(tag,g,h,0),actualcap(tag,g,h,1)
            assert hist[tag,z]==[fc,hc]
            if tag=='J':assert matrices[z]==[[v(a,b)for b in range(4)]for a in range(4)]
        for paired,(a,b) in enumerate(sets[:2]):
            n=(283*z+171)%1000
            sf,sh,c=split(a,b,n)
            targets=[]
            for s in ([1,-1] if paired else [1]):
                l=1 if s==1 else 2
                for (u,wu),(w,ww) in product(directs(tag,i,s),directs(tag,j,s)):
                    targets.append((idx(tag,u,w,l,l,g,h),wu*ww))
            r=Counter()
            if i==j==0:
                val=1+(z*517)%1999
                scale=Q(val,1000);u=Q('.05121516')
                r[p]-=u*(2*scale-scale**2)
                for m,t in [(fc,a),(hc,b)]:
                    for col,k in m.items():r[col]-=2*scale*u*t*k
                for col,_ in targets:r[col]+=Q(1,1+paired)
                cfg=[paired,n,val]
            else:
                u=Q('1.071198')
                r[p]-=u
                for m,t in [(f,sf),(hi,sh),(o,c)]:
                    for col,k in m.items():r[col]-=u*t*k
                cfg=[paired,n]
                for at,(col,cost) in enumerate(targets):
                    val=3212+at*27
                    cfg.append(val)
                    r[p]+=Q(val,10000*(1+paired))
                    r[col]+=cost*Q(10000,val*(1+paired))
            assert {j:ceil(v*10**10) for j,v in r.items() if v}==imp.splitrow(tab,hist,tag,z,cfg)
            count+=1
print('PASS 119 conditional cap orbits, both aggregate equations, all ordered projections and all 400 signed matrices.')
print('PASS 4000 support triples and',count,'synthetic rows covering every directed and paired event with distinct trial weights.')
