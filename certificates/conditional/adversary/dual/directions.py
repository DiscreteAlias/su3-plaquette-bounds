"""Construct the conditional tests and final block directions, using rational arithmetic."""
from projections import *
from math import factorial,ceil
from functools import lru_cache
from itertools import combinations_with_replacement

labels=[(0,0),(1,0),(0,1),(2,0),(0,2),(1,1)]
gain=Q('.2965')
single=Q('.05121516')
multiple=Q('1.071198')
def dim(r):
    x,y=r
    return (x+1)*(y+1)*(x+y+2)//2

def steps(r):
    x,y=r
    return [p for p in [(x+1,y),(x-1,y+1),(x,y-1)] if min(p)>=0]

def constants():
    # Multiplicity of each summand of (3+dual)^n. Scale Taylor sums by N!.
    N=64
    col=Counter({(0,0):1})
    a,b=Counter(),Counter()
    for n in range(N+1):
        assert sum(v*dim(r) for r,v in col.items())==6**n
        nxt=Counter()
        scale=factorial(N)//factorial(n)
        for r,v in col.items():
            if sum(r)<=10:
                a[r]+=v*scale
                b[r]+=v*scale*n
            for dest in steps(r):nxt[dest]+=v
            for dest in steps(r[::-1]):nxt[dest[::-1]]+=v
        col=nxt
    ta=Q(6**(N+1),N+1)/(1-Q(6,N+2))
    tb=Q(6**(N+1))/(1-Q(6,N+1))
    z,f=labels[:2]
    t=Q(a[f],3*(a[z]+ta))
    T=Q(a[f]+ta,3*a[z])
    lo=lambda r:Q(b[r],a[r]+ta)
    hi=lambda r:Q(b[r]+tb,a[r])
    assert t>Q('.422531739649983468165') and (lo(f)-hi(z))/6>Q('.153551738928099163997')
    assert single<9*t**6 and multiple<6*t**2
    assert min([Q(6)]+[lo(r) for r in a if 2<=sum(r)<6])-hi(z)>Q('1.9436')*(hi(f)-lo(z))
    c=3*T*(1+gain)
    assert 1<c<2 and 5*(2-c)>c and Q(9,6)*(3-c)>c-1
    assert min(Q(sum(a[u] for u in steps(r)),a[r]+ta) for r in a if 1<=sum(r)<10)>c
    powers={}
    for i,r in enumerate(labels):
        powers[i]=[]
        for u in steps(r):
            target=labels.index(u) if u in labels else 6
            fac=Q(dim(u)**2,3*dim(r)**2)
            lower=fac*a[r]/(a[u]+ta)
            upper=fac*(a[r]+ta)/a[u]
            assert ceil(10**7*lower)==ceil(10**7*upper)
            powers[i].append((target,Q(ceil(10**7*upper),10**7)))
    print('Verified t, delta, 1.9436 derivative multiplier, directed threshold, and upper-rounded channel costs.')
    return powers

def audit(d,B,M,packed):
    k,e,a,c,t,n=d
    powers=constants()
    @lru_cache(None)
    def event(tag,index):
        J=(tag=='J')
        ls=G if J else C
        m=3 if J else 6
        assert tag in ('J','seven') and 0<=index<m*m*len(ls)**2
        idx,h=divmod(index,len(ls))
        idx,g=divmod(idx,len(ls))
        i,j=divmod(idx,m)
        def col(p,q,u,v):return k[key(tag,p,q,u,v,ls[g],ls[h])]
        p=col(i,j,0,0)
        S=Counter(col(i,j,0,u) for u in range(1,m+1))
        O=Counter(col(i,j,u,v) for u,v in product(range(1,m+1),repeat=2))
        targets=[(col(min(r,m),min(s,m),1,1),x*y) for r,x in powers[i] for s,y in powers[j]]
        return p,S,O,targets
    raw=Counter()
    def channels(pack):
        keep=set()
        for tag,dirs in pack:
            for j,cfg in dirs:
                raw[tag]+=1
                p,S,O,outputs=event(tag,j)
                assert all(type(v)==int for v in cfg)
                K=Q(cfg[0],1000)
                assert 0<=K<1
                if len(outputs)==1:
                    assert len(cfg)==2 and 0<cfg[1]<2000
                    L=Q(cfg[1],1000)
                    scale=single*2*L
                    r=Counter({outputs[0][0]:1})
                    r[p]-=scale*(1-L/2)
                else:
                    assert len(cfg)==1+len(outputs) and min(cfg[1:])>0
                    scale=multiple
                    r=Counter({p:sum(Q(u,10000) for u in cfg[1:])-scale})
                    for (target,w),v in zip(outputs,cfg[1:]):r[target]+=w*Q(10000,v)
                # Source scale has already been rounded down while D and p are nonnegative.
                for h,x in S.items():r[h]-=scale*gain*K*x
                for h,x in O.items():r[h]+=scale*gain*K*K*x/(4*(1-K))
                row=canon({h:ceil(x*10**10) for h,x in r.items()})
                if row not in keep:
                    keep.add(row)
                    yield 'gain'+tag,dict(row)
    def minors(m):
        for idx,ll in m:
            assert type(ll)==int and 0<=idx<400
            p,S,O,_=event('J',idx)
            L=Q(ll,1000)
            # Evaluate both off-diagonals via the one fixed orientation.
            yield 'fixedMinor',dict(canon(weighted([(1,O),(-2*L,S),(L*L,{p:1})])))
    def fixed(params):
        assert len(params)==400
        pieces=[(1,{k['old','z']:1})]
        for j,(x,y,z) in enumerate(params):
            assert type(x)==int and 0<=x<1000 and y==z==0
            _,S,O,_=event('J',j)
            L=Q(x,1000)
            pieces.extend([(-L,S),(L*L/(4*(1-L)),O)])
        return 'fixedJ',dict(canon(weighted(pieces)))
    def form(mat,vec):
        assert len(vec)==len(mat) and all(type(x)==int for x in vec)
        r=Counter()
        for i,x in enumerate(vec):
            for j,y in enumerate(vec):
                if not x*y:continue
                cell=mat[i][j]
                if isinstance(cell,int):r[cell]+=x*y
                else:
                    for h,w in cell.items():r[h]+=x*y*w
        return dict(canon(r))
    def additions(groups):
        arm=list(B.values())
        for arms,ts,js,law in groups:
            for idx,v in arms:
                assert 0<=idx<34
                yield 'arm',{39934+h:x for h,x in form(arm[idx],v).items()}
            for idx,v in ts:
                assert 0<=idx<34
                yield 'slice',form(M[idx],v)
            yield fixed(js)
            # Index all five older laws by their original matrix convention.
            if law:
                import cuts
                todo=defaultdict(list)
                for kind,i,v in law:
                    assert kind=='M'
                    todo[i].append(v)
                for i,(tag,mat) in enumerate(cuts.configs(k)):
                    if i in todo:
                        assert all(mat[p][q]==mat[q][p] for p in range(len(mat)) for q in range(p))
                        for v in todo.pop(i):yield tag,form(mat,v)
                assert not todo
    def compare(start,end,rows):
        assert len(rows)==end-start
        for i,(kind,r) in enumerate(rows,start):
            assert kind==n[i] and r==a[i],(i,kind,n[i])
    groups,pack,_=packed('channel-dual')
    rows=list(additions(groups))+list(channels(pack))
    compare(48373-len(rows),48373,rows)
    pack,m,_=packed('linked-dual')
    compare(48373,49211,list(channels(pack))+list(minors(m)))
    W,pack,m,_=packed('further-dual')
    rows=list(additions(W))+list(channels(pack))+list(minors(m))
    compare(49211,51113,rows)
    counts=Counter(tag for tag,r in rows)
    assert [counts[x] for x in ('arm','slice','fixedJ','gainJ','gainseven','fixedMinor')]==[74,39,1,384,155,157]
    linked=packed('linked-point')
    assert sum(sum(linked[j]*x for j,x in r.items())<0 for tag,r in rows)==860
    print('Reconstructed all conditional rows, including',dict(raw),'before deduplication. Checked 1,902 final additions in order, 860 separating.')
