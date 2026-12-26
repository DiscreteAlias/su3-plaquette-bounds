"""Simultaneous output inequalities, exact arithmetic. No floating point."""
from family import *
from functools import lru_cache
from mixed import dim
from model import L
from itertools import product
def spectrum():
    # trace in the pairing is dual to the positive output trace
    for d in range(1,12):
        for j in range(d+1):
            R=d-j,j
            g=strength('seven',0)[L.index(R)-1 if d<=2 else 5]
            p=strength('seven',1)[L.index(R)-1 if d<=2 else 5]
            r,s=[sum(A[q]for q in step(R,sign))/(A[R]+TA) for sign in (False,True)]
            assert r>3*T_HI*(1+g) and (r+s)>6*T_HI*(1+p)
    C=3*T_HI*(1+Q('.8833221'))
    assert 2<C<3 and 6>3*T_HI*(1+Q('1.0873686'))
    for k0 in range(3):
        assert Q((12-k0)*(11-k0),(k0+1)*(k0+2)*(k0+3)*(k0+4))*(k0+4-C)>C-k0
    assert Q('1.071198')<6*T_LO**2
    print("Signed character bounds and directed prefactor pass.")
@lru_cache(None)
def strength(tag,par):
    assert tag in ('J','seven') and par in (0,1)
    g=('.2965948','.4302226','.5943384','.9262937','.7063459','.8833221')
    if par:g=('.3634087','.3634087','.7603161','.7603161','.7063459','1.0873686')
    c=tuple(map(Q,g))
    return c[:2]+(min(c[2:]),) if tag=='J' else c
@lru_cache(None)
def weights(tag,i):
    outs=split(i,tag=='J')
    R=L[i]
    labels=list(step(R,False))
    assert len(labels)==len(outs)
    for (v,w),r in zip(outs,labels):
        assert v==min(L.index(r)if r in L else 6,3 if tag=='J' else 6)
        assert w>=Q(dim(r)**2,3*dim(R)**2)*(A[R]+TA)/A[r]>0
    return outs
def positions(tag,z):
    if tag=='J':return divmod(z,20)
    return divmod(z,4)
def info(k,tag,z):
    assert tag in ('J','seven')
    co=tag=='J'
    assert type(z)==int and 0<=z<(400 if co else 16)
    g,h=positions(tag,z)
    if co:g,h=G[g],G[h]
    n=4 if co else 7
    def col(i,j,a,b):return k[state(tag,i,j,a,b,g,h)]
    rates=range(n-1);out=range(n)
    sources=[(i,j)for i,j in product(rates,repeat=2)]
    events=[(col(i,j,0,0),[col(i,j,r,0)for r in range(1,n)],
        Counter(col(i,j,r,s) for r,s in product(range(1,n),repeat=2))) for i,j in sources]
    targets=[col(a,b,1,1)for a,b in product(out,repeat=2)]
    return events,targets
@lru_cache(None)
def costs(tag):
    n=4 if tag=='J' else 7
    tab=[]
    for i,j in product(range(n-1),repeat=2):
        r=Counter()
        for (a,u),(b,v) in product(weights(tag,i),weights(tag,j)):r[n*a+b]+=u*v
        tab.append(r)
    return tab
def cap_support(sg,act,cfg):
    # eta and expanded gains. Test the independent upper bound on every square.
    R,eta,*alpha=cfg
    assert len(alpha)==len(sg) and all(type(a)==int for a in cfg)
    R,eta,*alpha=[Q(i,10**7) for i in cfg]
    m=min(sg)
    assert R>=0 and eta>=0 and all(a>=m and (a-g)**2<=4*eta*(a-m) for a,g in zip(alpha,sg))
    p,S,O=act
    assert len(S)==len(sg)
    r=Counter({p:-eta})
    for j,b in zip(S,alpha):r[j]+=b*R/(b+R)
    for j,v in O.items():r[j]-=v*R**2/(4*(R+m))
    return r
def price(d,tag,z,c,inputs):
    events,targets=info(d[0],tag,z)
    assert len(c)==len(targets) and all(type(x)==int and x>=0 for x in c)
    c=list(map(lambda v:Q(v,10**7),c))
    r=Counter()
    # Distinct ordered color bins can share a probability column by symmetry.
    for j,w in zip(targets,c):r[j]+=w
    used=set()
    for idx,h,cfg in inputs:
        assert type(idx)==int and 0<=idx<len(events) and idx not in used
        used.add(idx)
        assert type(h)==int and h>0
        h=Q(h,10**7)
        p,S,O=events[idx]
        src=cap_support(strength(tag,0),events[idx],cfg)
        src[p]+=1
        for j,v in src.items():r[j]-=Q('1.071198')*h*v
        for j,v in costs(tag)[idx].items():
            assert c[j]>0
            r[p]+=h*h*v/c[j]
    assert used
    return {j:ceil(10**13*v)for j,v in r.items() if v}
def price_rows(d,desc):
    seen=set()
    for tag,z,c,inputs in desc:
        put(d,price(d,tag,z,c,inputs),'combined'+tag,seen)

