"""Test the two disintegrations at a common, uncorrected pair of plane faces."""
from fractions import Fraction as Q
from itertools import product
from math import gcd
from copy import copy
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Enable assertions.")
if __name__=="__main__":
    sys.path.insert(0,str(Path(__file__).resolve().parent))

import law40
import benchmark36 as bm
import tensor39 as t
import feasible39
from graph19 import read


def mismatch(W):
    # Both members of the common pair have real trace -1/5.
    # Interpolation in the previous proof changes only J^4.
    sites,jj,sign,sw=t.orbit_data()
    assert 1 not in t.J and t.BAR[1]==1
    K=t.K
    w=[t.point(i)[3] for i in range(13)]
    assert min(w)>1
    assert (int(t.AX[0]),int(t.BX[0]))==(0,0)
    ell=[int(1+(int(a)!=int(b))) if b<5 else 0 for a,b in zip(t.AX,t.BX,strict=True)]
    lo=hi=rhs=0
    for i,j in product(range(13),repeat=2):
        index=((i*13+j)*13+1)*13+1
        v=W[int(jj[index])]
        mul=int(sw[index])
        # All entries used are charge-even. Use ordered masses on both sides.
        assert v[0]>0
        lo+=mul*v[0]*(w[i]-1)*(w[j]-1)
        hi+=mul*v[0]*(w[i]+1)*(w[j]+1)
        rhs+=mul*sum(x*y for x,y in zip(ell,v,strict=True))
    den=16*t.D
    return Q(lo,den*K*K),Q(hi,den*K*K),Q(rhs,den)


def exclusions():
    floors=[2426715207,2426712375,2402776903,2553596899]
    for (tag,_,_),w in zip(feasible39.POINTS,floors,strict=True):
        W=read(tag) if tag=='blend39' else read(tag)[1]
        lo,hi,rhs=mismatch(W)
        assert Q(w,10**12)<lo-rhs<=hi-rhs<Q(w+1,10**12)
        assert lo-rhs>Q(24,10000)
        print(tag,'overlap discrepancy',float(lo-rhs),'PASS',flush=True)


def seed(old,n):
    if n==0:return old
    assert n==1
    z=read('point38')
    return [249*a*z[2889]+b*old[2889] for a,b in zip(old,z,strict=True)]


def assign(x,change):
    den,edits=change
    assert type(den) is int and den>0 and len(edits)==161
    w=[a*den for a in x]
    ids=set()
    for j,v in edits:
        assert type(j) is int and type(v) is int and v!=0
        assert 0<=j<len(w) and j!=2889 and not 4735<=j<6258 and j not in ids
        ids.add(j)
        w[j]+=v*x[2889]
    d=gcd(*w)
    return [a//d for a in w]


def check(keys,s=None):
    exclusions()
    old=read('refit39')[0]
    assert keys['old','one']==2889
    assert {j for k,j in keys.items() if k[0]=='vertex'}==set(range(4735,6258))
    if s is not None:
        assert len(s.rows)==171312 and len(s.eq)==10570
        base=copy(s)
        base.rows=s.rows[:bm.COUNT]
        base.tags=s.tags[:bm.COUNT]
    upper=feasible39.UPPER
    for n,(tag,ceiling) in enumerate((('common40','0.50592835740307'),('join40','0.50591444607795'))):
        V,rotations,change=read(tag)
        x=assign(seed(old,n),change)
        assert len(x)==46052 and min(x)>0 and sum(x[4735:6258])==x[2889]
        if n==0:
            assert all(a*x[2889]==b*old[2889] for a,b in zip(old[4735:6258],x[4735:6258],strict=True))
        if s is not None:
            tight,y,value=bm.linear(base,x)
            assert tight==460 and 0<y<1
            assert all(bm.dot(r,x)>0 for r in s.rows[bm.COUNT:])
            assert value<Q(ceiling)<upper
            assert (int(value*10**14)+1)==Q(ceiling)*10**14
            print(tag,'all lattice constraints PASS, score below',ceiling,flush=True)
        lo,hi=law40.certify(keys,x[4735:6258],V,rotations)
        val=(3002544345,3002556946)[n]
        assert Q(val,10**9)<lo<=hi<Q(val+1,10**9)
        upper=Q(ceiling)
    if s is not None:
        low=Q('0.50249267916273')
        target=Q('0.52776954201452')
        assert upper-low==Q('0.00342176691522')
        assert feasible39.UPPER-upper==Q('0.00032883935299')
        assert target-upper==Q('0.02185509593657')
        assert (target-upper)*10000>8646*(target-low)
        print('0.50249267916273 < local overlap minimum < 0.50591444607795 PASS',flush=True)


if __name__=='__main__':
    from check_path31 import Quick
    check(Quick().k)
