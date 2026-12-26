"""Usage: OPENBLAS_NUM_THREADS=1 python3 -B check.py /path/to/trusted/build"""
from projections import caps,projections
from directions import audit
from pathlib import Path
import json,gzip,sys
from fractions import Fraction as Q
from collections import Counter,defaultdict
if not __debug__:raise RuntimeError('Requires assertions')
base=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(base/'calc'))
import extra,follow,continuation,channels6

def unique(pairs):
    d=dict(pairs)
    assert len(d)==len(pairs)
    return d

def packed(name):
    with gzip.open(base/'certificates'/(name+'.json.gz'),'rt') as f:
        return json.load(f,object_pairs_hook=unique)

def assemble():
    d,B=extra.assemble(False)
    extra.tie(d)
    pairs,M=extra.tensor(d)
    extra.start(d,M)
    Z,P,_=packed('channel-dual')
    for arms,ts,js,e in Z:
        assert e==[]
        extra.append(d,B,arms)
        for i,u in ts: extra.tcut(d,M,i,u)
        if js:extra.conditional(d,js)
    channels6.channel_rows(d,P)
    assert list(map(len,d[:3]))==[44482,12480,48373]
    P,m,_=packed('linked-dual')
    follow.augment(d,P,m)
    assert list(map(len,d[:3]))==[44482,12600,49211]
    W,P,m,z=packed('further-dual')
    continuation.further(d,B,M,W,P,m)
    assert list(map(len,d[:3]))==[44482,12600,51113]
    return d,B,M,z

def dec(x,n=22):
    i=(x*10**n)//1
    return f'{i//10**n}.{i%10**n:0{n}d}'

def residual(d,z,tables):
    k,e,a,c,t,n=d
    D,b,s=z
    assert type(D)==type(b)==int and D>0
    assert sorted(k.values())==list(range(len(k))) and c=={k['y',]:10000}
    assert len(n)==len(a) and all(type(j)==type(w)==int and 0<=j<len(k) for row in e+a+[t] for j,w in row.items())
    assert len(s)==20866 and all(type(w)==int and w and str(int(j))==j and 0<=int(j)<len(e)+len(a) for j,w in s.items())
    sl={j for m,j in k.items() if m[0]=='sl'}
    assert len(sl)==84 and sl.isdisjoint(t)
    bycol=defaultdict(list)
    used=Counter()
    for tag,w in s.items():
        i=int(tag)
        if i<len(e):r=e[i]
        else:
            u=i-len(e)
            assert w>0 and n[u] not in ('path','pathmargin')
            used[n[u]]+=1
            r=a[u]
        assert sl.isdisjoint(r)
        for j,x in r.items():bycol[j].append(w*x)
    assert sum(used.values())==10891
    assert sum(str(j) in s for j in range(12480,12600))==56
    assert sum(str(j+12600) in s for j in range(49211,51113))==1447
    with gzip.open(base/'evidence/search-rows.json.gz','rt') as f:sel=json.load(f)
    assert len(sel)==13469 and sel==sorted(set(sel)) and 0<=min(sel)<=max(sel)<len(a)
    assert {int(i)-len(e) for i in s if int(i)>=len(e)}<=set(sel)
    print('Weight support: 9,975 equations including 56 new U equations, 10,891 positive tests including 1,447 final additions. No path incidences.')
    excess={j:sum(bycol[j])+b*t.get(j,0)-D*(j==k['y',]) for j in range(len(k))}
    assert all(excess[j]==0 for j in sl)
    assert all(v>0 for v in t.values())
    debt=Counter()
    debt['square']=max([Q(0)]+[Q(excess[j],v) for j,v in t.items()])
    for key,j in k.items():
        if j not in t and excess[j]>0:debt[key[0]]+=excess[j]
    paid=Q(sum(debt.values()),D)
    y=Q(b,D)-paid
    t0=Q('.422531739649983468165')
    gap=Q('.153551738928099163997')
    u=t0+y*gap
    print('Raw',dec(Q(b,D)),'paid',dec(paid),'y',dec(y),'u',dec(u))
    assert 0<paid<Q('.000001332') and Q('.32034805')<y<1 and u>Q('.47172174')
    assert y>=Q('.3203480520914605280483') and u>=Q('.4717217401108565265393')
    grouped=set().union(*tables.values())
    def refined(r):
        billed=sum(max([Q(0)]+[Q(r[j],w) for j,w in tot.items()]) for tot in tables.values())
        billed+=sum(max(0,r[j]) for j in r if j not in grouped)
        return Q(b-billed,D)
    strong=refined(excess)
    assert y<=strong<1 and strong>=Q('.3203491130491637659424') and t0+gap*strong>=Q('.4717219030227567878801')
    print('One maximum per table: y',dec(strong),'u',dec(t0+gap*strong))
    rate,=[j for j,g in enumerate(n) if g=='old.rate' and str(j+len(e)) in s]
    r=excess.copy()
    for j,v in a[rate].items():r[j]-=s[str(rate+len(e))]*v
    charge=max([Q(0)]+[Q(r[j],w) for j,w in t.items()])+sum(max(0,v) for j,v in r.items() if j not in t)
    simpler=Q(b-charge,D)
    assert Q('.3203480520908478991363')<=simpler<1 and t0+gap*simpler>Q('.47172174')
    print('Dropping old.rate and using original charges: y',dec(simpler),'u',dec(t0+gap*simpler))
    return y

if __name__=='__main__':
    d,B,M,z=assemble()
    tables=caps(d)
    projections(d,B,M)
    audit(d,B,M,packed)
    residual(d,z,tables)
    print('PASS')
