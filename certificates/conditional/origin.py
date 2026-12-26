"""Rebuild all rows of the 51,113-test model."""
from pathlib import Path
import sys
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home/'prior'/'calc'))
from verifynew import *
from follow import augment
from continuation import further
from law import G,hg
from channels6 import events,split
from mixed import A,TA,B as BS,TB,step
def base():
    d,B=assemble()
    tie(d)
    Z,P,_=unpack(cert/'channel-dual.json.gz')
    mats,_=extend(d,B,Z,P)
    P,m,_=unpack(cert/'linked-dual.json.gz')
    augment(d,P,m)
    Z,P,m,proof=unpack(cert/'further-dual.json.gz')
    further(d,B,mats,Z,P,m)
    assert (len(d[0]),len(d[1]),len(d[2]))==(44482,12600,51113)
    assert dual(d,proof)>F('.32034805')
    return d,B,mats,proof
def signedkeys(k):
    return [[[k[state('J',0,0,a,b,g,h)] for b in range(4)] for a in range(4)] for g,h in product(G,G)]
def primal400(d,pt):
    """Whole 4 by 4 forms. Also check their binary restrictions."""
    n=dot(d[4],pt)
    total=0;zmin=None
    for M in signedkeys(d[0]):
        A=[[pt[j] for j in r]for r in M]
        p=A[0][0]; s=sum(A[0][1:]); o=sum(sum(r[1:])for r in A[1:])
        assert p*o>s*s and p>0
        zmin=p*o-s*s if zmin is None else min(zmin,p*o-s*s)
        for i in range(4):A[i][i]-=F(n,10**12)
        total+=pd(A)
    assert total==1600
    print('All 400 signed conditional matrices pass after 1e-12 shift. Minimum binary determinant',float(zmin/n**2))
def oldpsd(d,B,mats,pt,shift=F(1,10**11)):
    y=test_point(d,B,pt,shift)
    n=dot(d[4],pt)
    for M in mats:
        A=[[dot(r,pt) for r in a]for a in M]
        for i in range(4):A[i][i]-=shift*n
        pd(A)
    print('All 34 signed face slices also pass',float(shift),'shift. Objective exactly',y)
    return y
