"""Weyl denominator check and a second construction of the directed row coefficients."""
from fractions import Fraction as Q
from math import factorial,ceil
from collections import defaultdict,Counter
from itertools import product
import json,gzip,sys,pathlib
if not __debug__: raise RuntimeError("Enable assertions")
root=pathlib.Path(__file__).resolve().parents[2]
N=54
# Weyl denominator on diag(X,Y,(XY)^-1), with dominant exponent (2,1).
W={(2,1):1,(1,2):-1,(-1,1):1,(1,-1):-1,(-1,-2):1,(-2,-1):-1}
F=((1,0),(0,1),(-1,-1))
def mul(P,T):
    B=defaultdict(int)
    for (x,y),m in P.items():
        for i,j in T:B[x+i,y+j]+=m
    return B
def dom(P,r):
    p,q=r
    return P.get((p+q+2,q+1),0)
A=Counter(); B=Counter(); C=Counter()
R=[(d-j,j) for d in range(12) for j in range(d+1)]
for n in range(N+1):
    Y=mul(W,F)
    assert sum(v*i*j*(i-j)//2 for (i,j),v in W.items() if i>j>0)==6**n,n
    for r in R:
        m=dom(W,r)
        A[r]+=Q(m,factorial(n))
        B[r]+=Q(n*m,factorial(n))
        C[r]+=Q(dom(Y,r),factorial(n))
    W=mul(W,F+tuple((-i,-j)for i,j in F))
ta=Q(6**(N+1),factorial(N+1))/(1-Q(6,N+2))
tb=Q(6**(N+1),factorial(N))/(1-Q(6,N+1))
t=A[1,0]/(3*(A[0,0]+ta))
T=(A[1,0]+ta)/(3*A[0,0])
assert 6*t*t>Q('1.071198') and 9*t**6>Q('.05121516')
for d,N0,c,offset in [(1,10,3*T*Q('1.2965'),2),(2,12,Q('2.020'),4)]:
    low,r=min((C[i]/(A[i]+ta),i) for i in R if d<=sum(i)<N0)
    print('degrees',d,N0-1,'minimum at',r,float(low),'threshold',float(c))
    assert low>c
    for k in range(ceil(c)):
        l=N0-k
        ratio=Q(factorial(l)*factorial(k),factorial(l-offset//2)*factorial(k+offset))
        assert ratio*(k+offset-c)>c-k
nu=lambda i:B[i]/(A[i]+ta)
Nu=lambda i:(B[i]+tb)/A[i]
assert min([Q(6)]+[nu(i)for i in R if 2<=sum(i)<6])-Nu((0,0))>Q('1.9436')*(Nu((1,0))-nu((0,0)))
assert Q('2.020')>3*T*Q('1.5935')
sys.path.insert(0,str(root/'calc'))
import channels6 as impl
labels=[(0,0),(1,0),(0,1),(2,0),(0,2),(1,1)]
def dim(r):
    p,q=r
    return (p+1)*(q+1)*(p+q+2)//2
for i,(x,y) in enumerate(labels):
    for coarse in [False,True]:
        if coarse and i>2:continue
        pairs=impl.split(i,coarse)
        expected=[j for j in [(x+1,y),(x-1,y+1),(x,y-1)] if min(j)>=0]
        assert len(expected)==len(pairs)
        for j,(b,u) in zip(expected,pairs):
            assert b==min(labels.index(j) if j in labels else 6,3 if coarse else 6)
            r=labels[i]
            assert (r==j[::-1] and u>=Q(1,3)) or u>=Q(dim(j)**2,3*dim(r)**2)*(A[r]+ta)/A[j]
print('All concrete split bounds and coarse bins verified')
with gzip.open(root/'certificates/channel-dual.json.gz','rt') as f: _,pack,_=json.load(f)
# Add the follow-up selections to this independent comparison.
with gzip.open(root/'certificates/linked-dual.json.gz','rt') as f: pack+=json.load(f)[0]
if (root/'certificates/further-dual.json.gz').exists():
    with gzip.open(root/'certificates/further-dual.json.gz','rt') as f: pack+=json.load(f)[1]
class Echo:
    def __getitem__(self,x):return x
counts=Counter()
for tag in ['J','seven']:
    idx=list(impl.events(Echo(),tag))
    co=tag=='J'
    G=[i for i in product(range(4),repeat=4) if sum(i)==3] if co else list(range(4))
    size=4 if co else 7
    conj=[0,2,1,3] if co else [0,2,1,4,3,5,6]
    def key(e,c,a,b):
        res=[]
        for u,v,m,n in [(e,c,g,h),(c,e,h,g)]:
            for l,r in [(a,b),(b,a)]:
                res.append((u,v,l,r,m,n))
                cc=lambda x:(x[0],x[2],x[1],x[3]) if co else x
                res.append((conj[u],conj[v],conj[l],conj[r],cc(m),cc(n)))
        return (tag,min(res))
    events=list(product(range(size-1),range(size-1),G,G))
    assert len(events)==len(idx)
    for index,(i,j,g,h) in enumerate(events):
        p=key(i,j,0,0)
        M=Counter(key(i,j,0,u)for u in range(1,size))
        O=Counter(key(i,j,u,v)for u,v in product(range(1,size),repeat=2))
        targets=[(key(a,b,1,1),x*y)for a,x in impl.split(i,co)for b,y in impl.split(j,co)]
        assert (i,j,p,M,O,targets)==idx[index]
    for t,rows in pack:
        if t!=tag:continue
        for index,cfg in rows:
            i,j,p,M,O,targets=idx[index]
            k=Q(cfg[0],1000)
            row=Counter()
            if i or j:
                q=Q('1.071198')
                row[p]-=q
                for (dest,f),v in zip(targets,cfg[1:]):
                    row[p]+=Q(v,10000)
                    row[dest]+=f*Q(10000,v)
            else:
                l=Q(cfg[1],1000)
                q=2*Q('.05121516')*l
                row[p]-=q*(1-l/2)
                row[targets[0][0]]+=1
            for x,n in M.items(): row[x]-=q*Q('.2965')*k*n
            for x,n in O.items(): row[x]+=q*Q('.2965')*k*k*n/(4*(1-k))
            assert {x:ceil(y*10**10)for x,y in row.items()if y}==impl.chrow(None,idx[index],cfg)
            counts[tag]+=1
print('Checked 4176 indexed events, packed rows before deduplication',counts)
