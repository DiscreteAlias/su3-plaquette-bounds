"""Verify a proposed joint price on a square using at most 3 by 3 determinants.
No SDP solver. Upper coefficients of the maps must be nonnegative rationals.
The check is conservative at finite precision, including for signed demands.
"""
from itertools import product,combinations
from fractions import Fraction as Q
from collections import Counter
from functools import cache
import sectors27 as sx
from pair27 import root,bounds
if not __debug__:raise SystemExit("Enable assertions")
def psd(C,m):
    if any(m[i,i]<0 for i in C):return False
    if any(m[i,i]*m[j,j]<m[i,j]**2 for i,j in combinations(C,2)):return False
    if len(C)<3:return True
    i,j,k=C
    a,b,c=m[i,i],m[j,j],m[k,k]
    x,y,z=m[i,j],m[j,k],m[k,i]
    return a*b*c+2*x*y*z >= a*y*y+b*z*z+c*x*x
def sign(w,f):
    z={(sx.trial[b]-a)%3 for a,b in zip(w,f,strict=True)}
    assert len(z)==1 and 0 not in z
    return 1 if 1 in z else -1
def outputs(w,s):
    assert len(w)==4 and all(x in range(3)for x in w) and s in (-1,1)
    return list(product(*(sx.images[x]if s==1 else [sx.bar[v] for v in sx.images[sx.bar[x]]] for x in w)))
@cache
def graph():return sx.build()
def price(diag,coef):
    """Test sum diag[w] P_w >= 2 sum coef[w,f] Re Tr(R T_fw).
    The absolute coefficient of a physical map may be bounded above by coef.
    T is the bare trace operator with sign inferred by triality.
    Returns (boolean, number of sectors visited, nontrivial high eliminations).
    """
    for x,p in diag.items():
        assert len(x)==4 and all(0<=a<6 for a in x)
        assert type(p)in (int,Q)and p>=0
    for (w,f),p in coef.items():
        assert type(p)in (int,Q)and p>=0 and f in outputs(w,sign(w,f))
    nodes,edges,leaves=graph()
    d=lambda i:Q(diag.get(i,0))
    c=lambda w,f:Q(coef.get((w,f),0))
    total=0
    for count,(eta,words)in enumerate(sorted(nodes.items()),start=1):
        C=sorted(words);M={(i,j):(d(i)if i==j else Q(0)) for i,j in product(C,repeat=2)}
        for i,j in combinations(C,2):
            M[i,j]=M[j,i]=-(c(i,j)+c(j,i))*root(edges[eta][i,j][1],True)
        for f,X in leaves[eta].items():
            parents=[i for i in X if c(i,f)]
            if not parents:continue
            if not d(f):return False,count,total
            total+=1
            for i in parents:M[i,i]-=c(i,f)**2*X[i][2]/d(f)
            for i,j in combinations(parents,2):
                q=c(i,f)*c(j,f)*root(sx.value(X[i],X[j])[1],True)/d(f)
                M[i,j]-=q;M[j,i]-=q
        if not psd(C,M):return False,count,total
    return True,count,total
def example():
    w,v=(0,2,0,2),(2,1,2,1)
    groups=[[Q(z)for z in row.split()] for row in ['6.11 11.25 29.5','3.5 38.5 31500','42.25 340 5550']]
    r=Q('47.8');d={w:1,v:r};coeff={}
    L=bounds()
    for i,s in [(w,1),(v,-1)]:
        for f in outputs(i,s):
            d[f]=groups[f.count(4)][f.count(5)]
            a2=Q(1,9)/L[1][0]**2
            for j,k in zip(i,f):a2*=L[j][1]/L[k][0]
            coeff[i,f]=d[i]*root(a2,True)
    ok,n,m=price(d,coeff);assert ok and n==324
    print('Two-input row accepted',n,'sectors',m,'nontrivial high blocks')
    # Negative control. Removing the price on an active high output must fail.
    no=dict(d);no.pop((1,5,1,5))
    assert not price(no,coeff)[0]
    print('Zero-cost negative control rejected')
    # Check a single price with all 162 signed input words at once.
    # On the six-letter projection, ||M + M*|| <= 6. Low row sums
    # with both signs count low-low incidences twice in the real form.
    D={x:13 for x in product(range(6),repeat=4)}
    A={(x,f):1 for x in product(range(3),repeat=4)for s in (1,-1)for f in outputs(x,s)}
    ok,n,m=price(D,A)
    assert ok and n==324 and m==3390
    print('All directed maps',len(A),'sectors',n,'high blocks',m)
    print('JOINT PRICE PASS')
