"""A compact signed star test. No solver or input archive needed. Python 3.10+.
Every reduced variable is a TOTAL orbit mass, including all distinct images.
Rows N*4 and W*4 use a random distinguished wing and integer multiplicities.
"""
from itertools import product, combinations_with_replacement as bags
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import comb
import argparse, json, gzip
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable Python assertions")
C = range(4) # vacant, F+, F-, higher
bar = (0,2,1,3)
def types(c):
    return (0,1,3,6) if c==0 else ((2,4,5) if c!=3 else (7,4,5))
tokens=tuple(sorted((c,t) for c in C for t in types(c)))
def vec(seq,n):
    a=Counter(seq)
    return tuple(a[i] for i in range(n))
def ct(w):
    return vec((t for c,t in w),8)
def hist(w):
    return vec((c for c,t in w),4)
def nb(w):
    return Counter((c,t,hist(w[:i]+w[i+1:])) for i,(c,t) in enumerate(w))
def conjugate(w):
    return tuple(sorted((bar[c],t) for c,t in w))
def columns(w,word=None):
    d=Counter({('cnt',ct(w)):1,('hist',hist(w)):1})
    for key,m in nb(w).items():
        d['4near',key]+=m
    if word is not None:
        d['wing',binary_orbit(word)]+=1
        for key,m in interface(word).items():d['4side',key]+=m
    return d
def reduce_columns(words,func):
    by=Counter()
    for w in words:by.update(func(w))
    n=len(words)
    return [(k[0],k[1],v,n) for k,v in sorted(by.items())]
def small():
    seen=set()
    for w in bags(tokens,4):
        if w in seen:continue
        orbit={w,conjugate(w)}
        seen.update(orbit)
        assert min(orbit)==w
        yield w,len(orbit),reduce_columns(orbit,columns)
    assert len(seen)==1820

# Full binary leg patterns, opposite sign and the split for a sole active leg.
def letter(c,a,b):
    if c==0:
        if a+b==1:return (1,6)
        return (3,) if a else (0,)
    if a+b==0:return (7,) if c==3 else (2,)
    return (5,) if a*b else (4,)
alpha=tuple((c,a,b,t) for c,a,b in product(C,range(2),range(2)) for t in letter(c,a,b))
def reorder(w):
    for s in (1,-1):
        for i in range(4):
            yield tuple(w[(i+s*j)%4] for j in range(4))
def flip(w):return tuple((c,b,a,t) for c,a,b,t in w)
def images(w):
    dual=tuple((bar[c],a,b,t) for c,a,b,t in w)
    for u in (w,flip(w),dual,flip(dual)):yield from reorder(u)
def binary_orbit(w):
    b=tuple((int(c>0),a,d) for c,a,d,t in w)
    return min(z for u in (b,tuple((c,d,a) for c,a,d in b)) for z in reorder(u))
def interface(w):
    # One record for each possible distinguished position and a fixed cyclic direction.
    # Averaging over distinct orbit images restores reflection and end symmetries.
    d=Counter()
    for j in range(4):
        v=w[j:]+w[:j]
        rest=v[1:]
        g=vec((x[0] for x in rest),4)
        u=tuple(int(x[0]>0) for x in rest)
        flag=int(all(not(x[1] or x[2]) for x in rest))
        d[v[0],g,u,flag]+=1
    return d
def unpack(w):return tuple((c,t) for c,a,b,t in w)
def full():
    seen=set()
    for w in product(alpha,repeat=4):
        if w in seen:continue
        orbit=set(images(w))
        seen.update(orbit)
        assert min(orbit)==w
        yield w,len(orbit),reduce_columns(orbit,lambda v:columns(unpack(v),v))
    assert len(seen)==18**4

def hall(cnt,H):
    hits=[]
    for k in range(5):
        m=4-k
        rows={g:p for g,p in cnt.items() if sum(g[i] for i in (0,1,3,6))==k}
        assert sum(rows.values())==sum(p for h,p in H.items() if h[0]==k)
        for i in range(m+1):
            for j in range(i,m+1):
                if (i,j)==(0,m):continue
                lhs=sum(p for g,p in rows.items() if g[7]>=i and m-g[2]<=j)
                rhs=sum(p for h,p in H.items() if h[0]==k and i<=h[3]<=j)
                hits.append((k,i,j,rhs-lhs))
    return hits

def local_measure(pair):
    out=Counter()
    for w in pair:
        for p in (w,conjugate(w)):
            for key,m in columns(p).items():out[key]+=F(m,2*len(pair))
    return out

def example():
    # Two distributions. All opposites occupied. Two opposite-only, two with a leg.
    # First use the opposite-only positions, then the adjacent positions.
    high=(3,7); fund=(1,2); adjacent_high=(3,4); adjacent_fund=(1,4)
    A=local_measure([(fund,fund,adjacent_high,adjacent_fund),
                     (high,high,adjacent_high,adjacent_fund)])
    B=local_measure([(fund,high,adjacent_fund,adjacent_fund),
                     (fund,high,adjacent_high,adjacent_high)])
    def part(X,n):return Counter({k:v for (j,k),v in X.items() if j==n})
    def collapsed(X):
        v=Counter()
        for (c,t,g),r in part(X,'4near').items():v[c,t]+=r
        return v
    def no_sign(X):
        v=Counter()
        for g,r in part(X,'cnt').items():v[g[0],g[1]+g[6],g[2]+g[7],*g[3:6]]+=r
        return v
    assert part(A,'hist')==part(B,'hist') and no_sign(A)==no_sign(B)
    assert collapsed(A)==collapsed(B)
    G,H,N=part(A,'cnt'),part(B,'hist'),part(B,'4near')
    tests=hall(G,H)
    assert len(tests)==30 and min(q[-1] for q in tests)>=0
    one=sum(r for (c,t,g),r in N.items() if t==7 and g[3]==0)
    cap=sum(r for g,r in G.items() if g[7]==1)
    assert one==F(1,2) and cap==0
    print('Toy example passes all 30 interval tests and the single-wing marginal checks.')
    print('New row gives',one,'<=',cap,'which fails. Neither input is claimed to be a Wilson law.')

def test(directory=None):
    assert len(tokens)==13 and len(alpha)==18
    for name,stream in [('compact',small),('position',full)]:
        n=0;N=0; nnz=0; cats=defaultdict(set)
        f=gzip.open(directory/(name+'.jsonl.gz'),'wt') if directory else None
        for w,m,record in stream():
            if f:f.write(json.dumps([w,m,record],separators=(',',':'))+'\n')
            n+=1;N+=m
            sums=defaultdict(int)
            for k,r,a,b in record:
                assert b==m
                sums[k]+=a;cats[k].add(r);nnz+=1
            assert sums['cnt']==sums['hist']==m and sums['4near']==4*m
            if name=='position':assert sums['wing']==m and sums['4side']==4*m
        if f:f.close()
        print(name,'raw',N,'orbit columns',n,'nonzeros',nnz,'rows',{k:len(v) for k,v in cats.items()})
        if name=='compact':assert n==1060 and N==comb(16,4)
        else:assert N==18**4 and len(cats['wing'])==378
    # Verify the new row and its complement for every possible four-token multiset.
    for w in bags(tokens,4):
        g=ct(w);H=hist(w);N=nb(w)
        assert sum(m for (c,t,h),m in N.items() if t==7 and h[3]==0)<=int(g[7]==1)
        assert sum(m for (c,t,h),m in N.items() if t==2 and h[1]+h[2]==0)<=int(g[2]==1)
        assert H[0]==sum(g[i] for i in (0,1,3,6))
        assert g[7]<=H[3]<=4-H[0]-g[2]
    print('Both new event inclusions pass every one of the 1820 multisets.')
    example()
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--export',type=Path,default=None,help='create a new directory of sparse projection columns')
    args=p.parse_args()
    if args.export:args.export.mkdir()
    test(args.export)
