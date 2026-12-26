"""Exact independent check of simultaneous rows on arbitrary column indices.
Usage: python3 -B simultaneous.py WORK_DIR CONDITIONAL_DIR .../batch3.gz
One may supply later cumulative price batches instead of batch3.gz.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from functools import lru_cache
from math import ceil
import json,gzip,sys
from face_debit import primitive
from probability import cell,EXT,G,C,Z
import spectrum_audit as sp
if not __debug__:raise RuntimeError('Enable assertions.')

UNIT=10**7
SIGN=(2965948,4302226,5943384,9262937,7063459,8833221)
MEAN=(3634087,3634087,7603161,7603161,7063459,10873686)

def read(path):
    def unique(raw):
        d=dict(raw)
        assert len(d)==len(raw)
        return d
    with gzip.open(path,'rt')as f:return json.load(f,object_pairs_hook=unique)

def verify_spectrum(live):
    _,_,A,tail=sp.spectrum()
    thi=(A[1,0]+tail)/(3*A[0,0])
    margin=[]
    for d in range(1,12):
        for i in range(d+1):
            r=(i,d-i)
            k=sp.LABELS.index(r)-1 if d<=2 else 5
            gain=[sum(A[w] for w in sp.step(r,s))/(3*thi*(A[r]+tail))-1 for s in (1,-1)]
            margin.extend((gain[0]-Q(SIGN[k],UNIT),sum(gain)/2-Q(MEAN[k],UNIT)))
    assert min(margin)>0
    X=3*thi*(1+Q(SIGN[-1],UNIT))
    assert 2<X<3 and 6>3*thi*(1+Q(MEAN[-1],UNIT))
    for k in range(3):
        ratio=Q((12-k)*(11-k),(k+1)*(k+2)*(k+3)*(k+4))
        assert ratio*(k+4-X)>X-k
    for tag in ('J','seven'):
        for paired,rates in enumerate((SIGN,MEAN)):
            expected=rates[:2]+(min(rates[2:]),) if tag=='J' else rates
            assert tuple(Q(v,UNIT) for v in expected)==live.strength(tag,paired)
        size=4 if tag=='J'else 7
        for i in range(size-1):
            assert sp.channels(i,1,tag=='J')==live.weights(tag,i)
        for idx,(i,j) in enumerate(product(range(size-1),repeat=2)):
            assert dict(fused(tag,i,j))==live.costs(tag)[idx]
    print('Independent signed and mean gains, tails, and rounded weights pass. Smallest finite margin above',int(min(margin)*10**13),'times 1e-13.')

@lru_cache(None)
def fused(tag,i,j):
    coarse=tag=='J'
    n=4 if coarse else 7
    paths=Counter()
    for (x,u),(y,v) in product(sp.channels(i,1,coarse),sp.channels(j,1,coarse)):
        paths[x*n+y]+=u*v
    return paths

def bins(tag,z):
    assert tag in ('J','seven')
    ext=EXT[tag]
    assert type(z)==int and 0<=z<len(ext)**2
    u,v=divmod(z,len(ext))
    return ext[u],ext[v]

def independent(k,spec,stat):
    tag,z,prices,terms=spec
    g,h=bins(tag,z)
    coarse=tag=='J'
    size=4 if coarse else 7
    rates=SIGN[:2]+(min(SIGN[2:]),) if coarse else SIGN
    m=min(rates)
    assert len(prices)==size**2 and all(type(x)==int and x>=0 for x in prices)
    def at(i,j,u,v):return k[cell(tag,i,j,u,v,g,h)]
    row=Counter()
    dst=Counter()
    for idx,c in enumerate(prices):
        if c:
            i,j=divmod(idx,size)
            x=at(i,j,1,1)
            dst[x]+=1
            row[x]+=Q(c,UNIT)
    assert terms
    sources=set()
    incoming=Counter()
    paid=Counter()
    hit=False
    for idx,scale,cap in terms:
        assert type(idx)==type(scale)==int and scale>0 and 0<=idx<(size-1)**2 and idx not in sources
        sources.add(idx)
        i,j=divmod(idx,size-1)
        p=at(i,j,0,0)
        paid[p]+=1
        assert len(cap)==size+1 and all(type(a)==int for a in cap)
        R,eta,*alpha=cap
        assert R>=0 and eta>=0
        for a,v in zip(alpha,rates):
            assert a>=m and (a-v)**2<=4*eta*(a-m)
        # Compute the net rational coefficient on the source using integers
        # at scale 10^7. Prices index physical ordered bins before compression.
        amp=Q(scale,UNIT)
        linear=sp.LOW2*amp
        row[p]-=linear*Q(UNIT-eta,UNIT)
        for q,w in fused(tag,i,j).items():
            assert prices[q]>0
            incoming[q]+=1
            row[p]+=Q(scale**2,UNIT*prices[q])*w
        for u in range(1,size):
            a=alpha[u-1]
            row[at(i,j,0,u)]-=linear*Q(a*R,UNIT*(a+R))
            for v in range(1,size):
                col=at(i,j,u,v)
                hit|=col in dst
                row[col]+=linear*Q(R**2,4*UNIT*(m+R))
        stat['sources']+=1
        stat['eta positive']+=eta>0
        stat['R zero']+=R==0
    stat['specs']+=1
    stat['multi-input']+=len(terms)>1
    stat['shared bin']+=max(incoming.values())>1
    stat['target aliases']+=max(dst.values())>1
    stat['source aliases']+=max(paid.values())>1
    stat['activity-target collision']+=hit
    # Integer division implements the least outward integer directly.
    expected={}
    for j,v in row.items():
        if v:
            value=-((-v.numerator*10**13)//v.denominator)
            assert 0<=value-v*10**13<1
            expected[j]=value
    return expected

def audit(live,k,specs):
    d=k,[],[],None,None,[]
    proposed=[];seen=set()
    stats={tag:Counter()for tag in ('J','seven')}
    for spec in specs:
        tag=spec[0]
        expected=independent(k,spec,stats[tag])
        assert live.price(d,*spec)==expected
        r=primitive(expected)
        if r and r not in seen:
            seen.add(r)
            proposed.append(('combined'+tag,dict(r)))
            stats[tag]['distinct']+=1
    live.price_rows(d,specs)
    assert list(zip(d[5],d[2]))==proposed
    print('Simultaneous rows before and after deduplication',len(specs),len(proposed))
    for tag,ct in stats.items():print(tag,dict(ct))
    return proposed

def alphabet():
    k={}
    for tag in ('J','seven'):
        L=C if tag=='J' else Z
        E=EXT[tag]
        for event in product(L,L,L,L,E,E):
            key=cell(tag,*event)
            k.setdefault(key,len(k))
    assert len(k)==22452
    return k

def atlas(live,k):
    M,reps=live.atlas(k)
    groups=Counter()
    owner={}
    for n,(i,j,g,h) in enumerate(product(C,C,G,G)):
        expected=tuple(tuple(k[cell('J',i,j,u,v,g,h)]for v in C)for u in C)
        assert M[n]==expected
        p=expected[0][0]
        groups[p]+=1
        for row in expected:
            for j in row:assert owner.setdefault(j,p)==p
    assert len(M)==6400 and len(groups)==len(reps)==1676
    assert {M[i][0][0]for i in reps}==set(groups)
    print('Joint atlas',len(M),'orbits',len(groups),'multiplicities',dict(Counter(groups.values())))
    return M,reps,owner

def controls(live,k,specs):
    def reject(spec):
        try:live.price((k,),*spec)
        except AssertionError:return
        raise ArithmeticError('Damaged input accepted')
    tag,z,prices,terms=specs[0]
    idx,scale,cap=terms[0]
    reject([tag,z,prices,terms+terms[:1]])
    reject([tag,z,prices,[[idx,-scale,cap]]])
    reject([tag,z,[0]*len(prices),terms])
    reject([tag,z,prices,[[idx,scale,[cap[0],0,cap[2]+1,*cap[3:]]]]])
    print('Rejected duplicate input, negative amplitude, zero price on a reachable path and invalid signed support.')

if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit(__doc__)
    sys.path[:0]=[str(Path(s).resolve()) for s in sys.argv[1:3]]
    import charge as live
    verify_spectrum(live)
    k=alphabet()
    atlas(live,k)
    for block,specs in read(sys.argv[3])[0]:
        audit(live,k,specs)
        controls(live,k,specs)
