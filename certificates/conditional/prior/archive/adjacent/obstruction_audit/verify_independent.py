"""Original Joint obstruction audit. Run with python3 -B verify_independent.py.
The source may live alongside model.py or in the sibling directory joint/.
Only model.emit supplies indices and the original rows. The moments, positive
matrices and the three additional separating inequalities are reconstructed here.
"""
from itertools import product
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
import sys, json
from collections import Counter
from functools import lru_cache
if not __debug__:
    raise RuntimeError('Run without optimization to retain exact assertions.')
here=Path(__file__).resolve().parent
location=here.parent
package=here if (here/'model.py').exists() else location/'joint'
archive=location/'result'/'Lunars-SU3-Joint-Checks.zip'
if archive.exists():
    with ZipFile(archive) as zipped:
        for fn in ('model.py','positive.json','prior-positive.json','repaired.json',
                   'star/rows.py','star/previous/system.py','star/previous/spectrum.py',
                   'star/previous/base/moments.py','star/anchors.txt','star/witnesses.txt',
                   'extra.txt','forms.txt','Joint.tex'):
            assert zipped.read(fn)==(package/fn).read_bytes()
sys.path.insert(0,str(package))
from model import emit
I,eq,ge,cost,tot,nm=emit()
assert (len(I),len(eq),len(ge),nm.count('product'))==(3457,689,14080,712)
D=(0,2,1,4,3,5,6)
Y=range(7)
Ks=range(4)
def PD(A):
    # Exact unpivoted LDL^t 
    n=len(A)
    assert all(A[i][j]==A[j][i] for i,j in product(range(n),repeat=2))
    L=[{} for i in range(n)]
    d=[]
    for i in range(n):
        for j in range(i+1):
            piv=F(A[i][j])-sum(L[i][k]*d[k]*L[j][k] for k in range(j))
            if j==i:
                assert piv>0
                L[i][i]=1
                d.append(piv)
            else:
                L[i][j]=piv/d[j]
    return min(d)
def orbit(values):
    e,c,a,b,k=values
    for u,v in ((a,b),(b,a)):
        yield (e,c,u,v,k)
        yield (D[e],D[c],D[u],D[v],k)
def allcounts(n=4,b=8):
    if b==1:yield (n,)
    else:
        for i in range(n+1):
            for ll in allcounts(n-i,b-1): yield (i,*ll)
def binwing(c,a,b):
    h=(a!=0)+(b!=0)
    return ((0,1 if max(a,b)<=2 else 6,3) if not c else (2 if c<=2 else 7,4,5))[h]
def split(g):
    return (g[0],g[1]+g[6],g[3]),(g[2]+g[7],g[4],g[5])
def binary(C):
    B=[[[F() for j in range(16)] for i in range(16)] for n in range(5)]
    @lru_cache(None)
    def placements(h):
        n=sum(h)
        states=[]
        for word in product((0,1,2),repeat=n):
            if tuple(word.count(i) for i in range(3))!=h:continue
            for coins in product(range(2),repeat=h[1]):
                s=iter(coins)
                i=j=0
                for l,d in enumerate(word):
                    if not d:continue
                    if d==2:i+=1<<l;j+=1<<l
                    elif next(s):i+=1<<l
                    else:j+=1<<l
                states.append((i,j))
        return states
    for g,amt in C.items():
        p,q=split(g); n=sum(p)
        V,W=placements(p),placements(q)
        share=F(amt,len(V)*len(W))
        for (i,j),(a,b) in product(V,W):
            B[n][i+(a<<n)][j+(b<<n)]+=share
    for n,A in enumerate(B):
        assert sum(map(sum,A))==sum(z for g,z in C.items() if sum(split(g)[0])==n)
        for a,b in product(range(2),repeat=2):
            for s,t in [(0,n),(n,4)]:
                if s==t:continue
                item=(0 if s==0 and n>0 else 1)
                mass=sum(A[i][j] for i,j in product(range(16),repeat=2) if ((i>>s)&1)==a and ((j>>s)&1)==b)
                assert mass==sum(F(split(g)[item][a+b]*z,(t-s)*(1+(a!=b))) for g,z in C.items() if sum(split(g)[0])==n)
    return B
def read(name):
    x=json.loads((package/name).read_text())
    assert len(x)==len(I) and all(type(z)==int and z>=0 for z in x)
    Dots=lambda row:sum(x[j]*v for j,v in row.items())
    assert not any(Dots(row) for row in eq)
    violations=[(k,tag) for k,(tag,row) in enumerate(zip(nm,ge)) if Dots(row)<0]
    prior=name=='prior-positive.json'
    assert len(violations)==(61 if prior else 0)
    assert (prior and violations and all(tag=='product' for k,tag in violations)) or (not prior and not violations)
    mu={key:x[I[min(orbit(key))]] for key in product(Y,Y,Y,Y,Ks)}
    C={g:x[I['cnt',g]] for g in allcounts()}
    H={(e,g):x[I['hist',e,g]] for e in (0,1,2,5) for g in allcounts(4,4)}
    M=Counter()
    for (e,c,a,b,k),v in mu.items():M[e,a,c,b]+=v
    for w,p in M.items():
        assert all(M[rr[i:]+rr[:i]]==p for u in [w,tuple(D[j] for j in w)] for rr in [u,u[::-1]] for i in range(4))
    total=sum(M.values())
    assert total==Dots(tot)==x[I['old','one']]==sum(H.values())
    assert x[I['y',]]*10000==Dots(cost)
    countproj=Counter(); histproj=Counter();q=Q=b0=bF=floor=0
    cls=(0,1,2,5,5,5,5)
    for (e,c,a,b,k),v in mu.items():
        if e==0:countproj[binwing(c,a,b),k]+=4*v
        histproj[cls[e],cls[c],k]+=4*v
        if e:q+=v
        if e>=3:Q+=v
        if (c,a,b)==(5,0,0):
            if e==0:b0+=v
            elif e in (1,2):bF+=v
        floor+=v*(0,10000,10000,20921,20921,19436,29921)[e]
    assert (q,Q, floor)==(x[I['old','q']],x[I['old','Q']],10000*x[I['floor',]])
    assert sum(C.values())==total-q
    assert sum(g[0]*(g[0]-1)*z for g,z in C.items())==12*x[I['old','U']]
    for g,z in C.items():
        for j,p in enumerate(g):
            if p:countproj[j,sum(split(g)[0])-(j in (0,1,3,6))]-=p*z
    for (e,g),z in H.items():
        assert H[D[e],(g[0],g[2],g[1],g[3])]==z
        for j,p in enumerate(g):
            if p:histproj[e,(0,1,2,5)[j],g[0]-(j==0)]-=p*z
    assert not any(countproj.values()) and not any(histproj.values())
    if name=='repaired.json':
        print(name,'all original rows pass')
        return x,total,mu,C,H,M
    pivots=[PD([[mu[e,c,a,b,k] for b in Y] for a in Y]) for e,c,k in product(Y,Y,Ks)]
    assert len(pivots)==196
    P=sum(z*F(-3,4)**(2*g[0]+g[1]+g[6]) for g,z in C.items() if sum(split(g)[0])==3)/total
    yy=F(x[I['y',]],total)
    assert abs(yy-(F('.311') if prior else F('.314')))<F('1e-12')
    print(name,total,yy,'moments y q Q b0 bF floor',*[float(k/total) for k in (x[I['y',]],q,Q,b0,bF,F(floor,10000))])
    print('min leg pivot',float(min(pivots)/total),'product',P,float(P),'negative rows',len(violations))
    if prior:assert F('-.0104310')<P<F('-.0104309')
    else:print('min binary pivots',*[float(PD(A)/total) for A in binary(C)])
    return x,total,mu,C,H,M
def separate(name):
    _,total,mu,C,_,_=read(name)
    def vec(n):
        return (n,0,0,0,0,0,4-n,0)
    A,B,L=[C[vec(j)] for j in (4,3,2)]
    # At the endpoint with a sole higher leg, five incident labels are known.
    # Gauge invariance requires the sixth edge to carry its dual. On the
    # new square those two cyclic labels agree. Union over 2 endpoints x 4 legs.
    HH=sum(z for (e,c,a,b,k),z in mu.items() if min(e,b)>=3)
    matching=sum(z for (e,c,a,b,k),z in mu.items() if e==b and e>=3)
    any_opposite=sum(z for g,z in C.items() if g[0]+g[2]+g[7]==3 and g[6]==1)
    assert any_opposite>=B>8*HH>=8*matching
    print('single higher leg B, 8 HH, 8 matching, broader B',
          *(float(F(z,total)) for z in (B,8*HH,8*matching,any_opposite)))
    print('B minus 8 HH is',B-8*HH,'over',total)
    # Site reflection with the perpendicular wings deleted and test
    # (sole higher leg) - 1/5 (empty wing). Necessary 2A - 5B + 25L >= 0.
    site=F(2*A-5*B+25*L,50*total)
    assert site<0
    print('site reflection value',site,float(site))
    # Parallel source (R,S)=(3,3), two vacant legs and k=0.
    # Joint (3) and Cauchy with weights (1,1,1,2)/5 on the four ordered
    # (bar3,bar3),(bar3,6),(6,bar3),(6,6) outputs. Outward bounds from
    # Joint constants.py are used for the squared source and individual v.
    theta={2:F('.33334'),3:F('2.07182')}
    lhs=F('.2868')*mu[1,1,0,0,0]/total
    rhs=sum(5*theta[j]*theta[l]*mu[j,l,1,1,0]/(1+(j==l==3))
            for j,l in product((2,3),repeat=2))/total
    assert lhs>rhs
    print('parallel (3,3) squared source lower',float(lhs),
          'channel upper',float(rhs),'gap',lhs-rhs)
if __name__=='__main__':
    for name in ('prior-positive.json','positive.json','repaired.json'):
        separate(name)
    print('PASS. All three witnesses fail all three additional inequalities.')
