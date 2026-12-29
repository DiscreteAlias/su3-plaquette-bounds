"""Expand verified pair prices into distinct sparse rows in the current LP coordinates."""
from corners27 import norm,locations,index,read
from collections import Counter
from fractions import Fraction as Q
def rows(s):
    sites=list(locations());D=10**12;bump=Q(10000001,10000000)
    seen=set()
    for j,w,g,v,h,diag,F0,bill,wa,wb in read('pairplan27'):
        loc=sites[j]
        u,z,a,b=[Q(k,D)for k in diag]
        ix=lambda x:index(s,loc,x)
        R=Counter()
        R[ix(w)]+=bump*u-2*a
        R[ix(v)]+=bump*z-2*b
        for f,k in zip(F0,bill,strict=True):R[ix(f)]+=bump*Q(k,D)
        r=norm(R)
        key=tuple(sorted(r.items()))
        if key not in seen:
            yield 'pair27.'+loc[0],r
            seen.add(key)
def check(s):
    z=read('sample27')
    added=list(rows(s))
    assert all(sum(z[j]*c for j,c in row.items())<0 for tag,row in added)
    print('Distinct integer rows',len(added),Counter(tag for tag,row in added))
    return added
def append_checked(s):
    from stress27 import test
    test(s)
    for tag,row in check(s):s.ge(tag,row)
