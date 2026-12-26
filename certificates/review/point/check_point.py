"""Independent integer checks on the conditional point. Python 3.11+, no solver."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations, permutations
from pathlib import Path
from math import prod
import argparse, csv, gzip, json, sys, io
from contextlib import redirect_stdout

if not __debug__:
    raise RuntimeError('Assertions required')
OUT=Path(__file__).resolve().parent
C=range(4)
bar=(0,2,1,3)
G=[g for g in product(C,repeat=4) if sum(g)==3]
assert len(G)==20
hist=lambda g: (g[0],g[2],g[1],g[3])
def read(path):
    with gzip.open(path,'rt') as f:
        return json.load(f)
def tab(offset,tag,N,bins,rev,dual):
    # Populate each symmetry orbit, storing the column itself (not orbit weights).
    look={}
    keys={}
    for e,c,a,b,g,h in product(N,N,N,N,bins,bins):
        if (e,c,a,b,g,h) in look:continue
        j=offset+len(keys)
        orbit={(e,c,a,b,g,h),(c,e,a,b,h,g)}
        orbit|={(i,k,m,l,u,v) for i,k,l,m,u,v in orbit}
        orbit|={(rev[i],rev[k],rev[l],rev[m],dual(u),dual(v)) for i,k,l,m,u,v in orbit}
        keys[tag,min(orbit)]=j
        for w in orbit:
            assert w not in look
            look[w]=j
    assert len(look)==len(N)**4*len(bins)**2
    return look,keys
orders=[s for n in range(1,5) for s in combinations(C,n)]
terms={s:[(tuple(zip(s,p)),(-1)**sum(i>j for i,j in combinations(p,2))) for p in permutations(s)] for s in orders}
def det(A,s):
    return sum(e * prod(A[i][j] for i,j in indices) for indices,e in terms[s])
def val(A,w):
    return sum(w[a]*w[b]*A[a][b] for a,b in product(C,repeat=2))
def scaled(A,d,n):
    return [[d*x-(n if i==j else 0) for j,x in enumerate(row)] for i,row in enumerate(A)]
def asdigits(u):return ''.join(map(str,u))
def census(X,J,x,N):
    counts=defaultdict(Counter)
    distinct=defaultdict(set)
    short=list(w for w in product(range(-1,2),repeat=4) if any(w) and next(i for i in w if i)==1)
    best=None
    rows=[]
    shifted=0
    marg=Counter()
    failing=[0]*15
    for e,c,g,h in product(C,C,G,G):
        ids=[[J[e,c,a,b,g,h] for b in C] for a in C]
        A=[[x[j] for j in row] for row in ids]
        for a,b in product(C,repeat=2):
            assert ids[a][b]==ids[b][a] and A[a][b]>=0
            marg[e,c,a,b,g[0],h[0]]+=A[a][b]
        p=A[0][0]
        S=sum(A[0][1:])
        O=sum(sum(r[1:]) for r in A[1:])
        ds=[det(A,s) for s in orders]
        neg=[i for i,d in enumerate(ds) if d<0]
        for i in neg:failing[i]+=1
        cuts=[val(A,w) for w in short]
        u=min(cuts)
        k=counts[e,c]
        k.update(total=1,psd_bad=int(bool(neg)),binary_bad=int(p*O<S*S),
            short_bad=int(u<0),pm_bad=int(p-2*S+O<0),pd=int(min(ds)>0),singular_psd=int(min(ds)==0))
        if neg:
            j=len(orders[neg[0]])
            k['first_'+str(j)]+=1
            distinct['bad_sym'].add(tuple(sorted(sum(ids,[]))))
        distinct['all_sym'].add(tuple(sorted(sum(ids,[]))))
        if u<0 and (best is None or u<best[0]):best=(u,(e,c,g,h),short[cuts.index(u)],ids,A,ds)
        if e==c==0:
            assert min(ds)>0 and p*O>S*S
            T=scaled(A,10**12,N)
            assert min(det(T,s) for s in orders)>0
            shifted+=1
        rows.append([e,c,asdigits(g),asdigits(h),int(bool(neg)),p*O-S*S,p-2*S+O,u,*ds])
    assert all(marg[w]==x[j] for w,j in X.items())
    assert sum(marg.values())==N
    print('All ordered J-to-X marginals verified. Vacant 10^-12 shifted PD',shifted)
    print('e c total negativePSD binary neg(1,-1,-1,-1) neg(short) first2 first3 first4 PD PSDsingular')
    fields='total psd_bad binary_bad pm_bad short_bad first_2 first_3 first_4 pd singular_psd'.split()
    for a,t in list(counts.items())+[(('All',''),sum(counts.values(),Counter()))]:
        print(*a,*(t[f] for f in fields))
    print('Number of distinct column multisets among all and failing matrices',len(distinct['all_sym']),len(distinct['bad_sym']))
    print('Negative minor counts by index',dict(zip(map(asdigits,orders),failing)))
    u,w,v,ids,A,ds=best
    print('Most negative {-1,0,1} quadratic',w,v,F(u,N),'IDs',ids,'Matrix raw',A)
    print('Minors of this example (raw)',ds)
    for e,c,g,h,v in [
        (0,1,(2,0,1,0),(1,0,1,1),(1,-1,-1,-1)),
        (1,1,(1,1,0,1),(1,1,1,0),(0,1,-1,0))]:
        ids=[[J[e,c,a,b,g,h] for b in C] for a in C]
        A=[[x[j] for j in row] for row in ids]
        P=A[0][0];S=sum(A[0][1:]);O=sum(sum(r[1:]) for r in A[1:])
        q=F(val(A,v),N)
        assert q<0 and (P*O>S*S)==bool(e)
        print('Separator',(e,c,g,h),v,q,'pO-S²',F(P*O-S*S,N*N),'IDs',ids)
        print('Negative principal minors',[(s,F(det(A,s),N**len(s))) for s in orders if det(A,s)<0])
    with open(OUT/'minors.csv','w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['e','c','g','h','failsPSD','pO-S2','p-2S+O','min_ternary',*('M'+asdigits(s) for s in orders)])
        out.writerows(rows)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('base',type=Path,nargs='?',default=OUT.parents[2]/'cascade'/'delivery')
    p.add_argument('--quick',action='store_true')
    args=p.parse_args()
    base=args.base.resolve()
    x=read(base/'evidence'/'conditional-point.json.gz')
    assert len(x)==44720 and all(type(v) is int and v>=0 for v in x)
    X,kx=tab(7586,'X',C,C,bar,lambda t:t)
    J,kj=tab(7586+len(kx),'J',C,G,bar,hist)
    N=sum(x[i] for i in J.values())
    assert 0<N==sum(x[i] for i in X.values())
    print('Inferred X/J base offsets and widths',7586,len(kx),7586+len(kx),len(kj),'N',N,flush=True)
    census(X,J,x,N)
    if args.quick:return
    more(base,x,N,J,kx,kj)

def compare(base,x,N,J):
    # Run after the independent raw census. Read no stored verdict during the scan.
    with open(base/'checked'/'all-axial.csv') as f,open(OUT/'minors.csv') as r:
        source=csv.reader(f); own=csv.reader(r)
        next(source);next(own)
        size=0
        for rec,d in zip(source,own,strict=True):
            e,c=map(int,d[:2]);g,h=[tuple(map(int,t)) for t in d[2:4]]
            p=x[J[e,c,0,0,g,h]]
            S=sum(x[J[e,c,0,i,g,h]] for i in (1,2,3))
            O=sum(x[J[e,c,i,k,g,h]] for i,k in product((1,2,3),repeat=2))
            first=next(((s,int(v)) for s,v in zip(orders,d[8:]) if int(v)<0),((),0))
            s,t=first
            vals=(e,c,g,h,F(p,N),F(S,N),F(O,N),F(int(d[6]),N),F(int(d[5]),N*N),s,F(t,N**len(s)))
            assert rec==list(map(str,vals))
            size+=1
    assert size==6400
    print('After independent computation: 11 source CSV fields agree on each of',size,'records.')
def make(base):
    # Supply only the row generators. Bypass inherited primal/dual and matrix verdict functions.
    sys.path.insert(0,str(base))
    with redirect_stdout(io.StringIO()):
        import upgrade as gen
        cert=base/'prior'/'certificates'
        d,B=gen.assemble(check=False)
        gen.tie(d)
        Z,P,_=read(cert/'channel-dual.json.gz')
        face,_=gen.extend(d,B,Z,P)
        P,m,_=read(cert/'linked-dual.json.gz')
        gen.augment(d,P,m)
        W,P,m,_=read(cert/'further-dual.json.gz')
        gen.further(d,B,face,W,P,m)
        aux=gen.start400(d,face)
        gen.extend400(d,B,face,aux,read(base/'evidence'/'first.json.gz')[0])
    return d,B,face
def dot(r,x):
    return sum(v*x[j] for j,v in r.items())
def more(base,x,N,J,kx,kj):
    compare(base,x,N,J)
    d,B,face=make(base)
    k,eq,ub,cost,total,names=d
    assert (len(k),len(eq),len(ub),len(names))==(44720,12602,55960,55960)
    assert sorted(k.values())==list(range(len(x))) and dot(total,x)==N==x[k['old','one']]
    assert all(k[code]==i for dic in (kx,kj) for code,i in dic.items())
    print('X and J column IDs agree with generators. Linear system',len(k),len(eq),len(ub))
    y=k['y',]
    assert y not in total and all(y not in r for r in eq)
    assert cost=={y:10000}
    bound=[]
    for idx,r in enumerate(ub):
        if r.get(y,0)>0:
            bound.append((x[y]-F(dot(r,x),r[y]),idx))
    low,idx=max(bound)
    assert 0<low<=x[y]
    print('Raw objective y',F(x[y],N),'minimum at fixed other entries',low/N)
    print('Limits',[(i,names[i]) for z,i in bound if z==low],'number of objective lower bounds',len(bound))
    for t,u in [('raw',x[y]),('tight',low)]:
        z=[i*u.denominator for i in x];z[y]=u.numerator
        assert all(type(v) is int and v>=0 for v in z)
        assert dot(total,z)==N*u.denominator
        assert all(dot(r,z)==0 for r in eq)
        slack=[dot(r,z) for r in ub]
        assert min(slack)>=0
        print(t,'passes all equations and inequalities, slack zero count',slack.count(0),
            'strictly positive',sum(t>0 for t in slack))
    assert low/N<F(335,1000)
    print('Strictly positive raw coordinates',sum(i>0 for i in x),'of',len(x),'max non-slack',max(F(x[v],N) for code,v in k.items() if code[0]!='sl'))
    extra(x,N,J,k,B,face)
def posdef(A):
    # Schur complement by symmetric integer elimination, including divisibility checks.
    m=len(A)
    assert all(A[i][j]==A[j][i] for i,j in product(range(m),repeat=2))
    q=1
    while A:
        h=A[0][0]
        assert h>0
        B=[]
        for r in A[1:]:
            t=[divmod(h*x-r[0]*y,q) for x,y in zip(r[1:],A[0][1:])]
            assert all(not b for a,b in t)
            B.append([a for a,b in t])
        A=B
        q=h
def arm(k,x,N,B,J):
    # Reconstruct all 256 ordered assignments, including their two 4-bit legs.
    A=defaultdict(lambda:[[0]*16 for i in range(16)])
    seen=set()
    for key,j in k.items():
        if key[0]!='position':continue
        word=key[1]
        orbit=set()
        for flip,sign,rot,step in product((0,1),(0,1),C,(-1,1)):
            w=[word[(rot+step*i)%4] for i in C]
            orbit.add(tuple((bar[c] if sign else c,b if flip else a,a if flip else b,t) for c,a,b,t in w))
        assert word==min(orbit) and not seen.intersection(orbit)
        seen.update(orbit)
        assert 32%len(orbit)==0
        for w in orbit:
            fixed=tuple(c for c,a,b,t in w)
            i=sum(a<<i for i,(c,a,b,t) in enumerate(w))
            l=sum(b<<i for i,(c,a,b,t) in enumerate(w))
            A[fixed][i][l]+=x[j]*(32//len(orbit))
    assert len(seen)==18**4 and len(A)==256 and len(B)==34
    assert sum(sum(map(sum,M)) for M in A.values())==32*sum(x[j] for w,j in J.items() if w[0]==0)
    for labels,M in A.items():
        if labels in B:
            assert all(M[i][l]==32*sum(x[39934+j]*a for j,a in B[labels][i][l].items()) for i,l in product(range(16),repeat=2))
        posdef(scaled(M,10**11,32*N))
    print('All 256 ordered arm blocks of size 16 pass 10^-11 shift, 34 representatives agree.')
def faces(k,x,N,face,J,cap):
    def key(a,b,c):
        return min(tuple(sorted(tuple(sorted((f[i],f[j]))) for i,j in (a,b,c))) for f in (C,bar))
    def mu(*w):
        u=x[k['faces',key(*w)]]
        return 2*u-N if all(a!=b for a,b in w) else u
    reduced=set()
    mass=Counter()
    for w,j in J.items():mass[w[:4]]+=x[j]
    for i,j,a,b in product(C,repeat=4):
        M=[[mu((i,j),(a,b),(u,v)) for v in C] for u in C]
        assert sum(map(sum,M))==mass[i,j,a,b]
        T=scaled(M,10**11,N)
        assert all(det(T,s)>0 for s in orders)
        reduced.add(tuple(tuple(r) for r in M))
        if i==j==a==b==0:
            assert cap==(sum(M[1])+sum(M[2]),sum(M[3]))
    assert len(face)==34
    assert all(tuple(tuple(dot(v,x) for v in line) for line in m) in reduced for m in face)
    print('All 256 ordered face blocks of size 4 pass 10^-11 shift, 34 representatives agree.')
def extra(x,N,J,k,B,face):
    from envelope import checkpack
    assert min(i for code,i in k.items() if code[0]=='seven')==26642
    seven,ks=tab(26642,'seven',range(7),C,(0,2,1,4,3,5,6),lambda t:t)
    assert all(k[code]==i for code,i in ks.items())
    assert sum(x[j] for j in seven.values())==N
    cap=checkpack(x,N,J,seven,G,k)
    faces(k,x,N,face,J,cap)
    arm(k,x,N,B,J)
    print('Complete exact point audit passed.')

if __name__=='__main__':main()
