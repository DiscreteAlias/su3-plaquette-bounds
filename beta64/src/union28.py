"""One common nontrivial central output, simultaneous one-path and two-path insertions."""
from patch28 import *
from retained28 import charges
from math import comb
def common(data,d):
    V={}
    for a,b in combinations_with_replacement(range(1,16),2):
        I=[1<<i for i in range(4) if (1<<i)&d&a&b]
        n=len(I)
        if not n:continue
        R=Counter()
        j,z=data[1,d,a,b]
        R[j]+=Q(8+max(n,comb(n,2)),9)*z
        for k,c in [(1,SINGLE),(2,charges(2)[1])]:
            for B in combinations(I,k):
                m=sum(B)
                j,z=data[0,d^m,a^m,b^m]
                R[j]-=c*z
        V[a,b]=R
    return V
def append(s):
    data=positions(s);seen=set();ini=len(s.rows)
    # Remove the old single-channel inequalities whenever fewer than two bits contribute.
    for d in ZSET[1:]:
        V=common(data,d)
        for x in elementary():
            if not any(x[a] and (d&a).bit_count()>=2 for a in range(16)):continue
            r=norm(proposal(V,x));key=tuple(sorted(r.items()))
            if r and key not in seen:
                seen.add(key);s.ge('union28',r)
    print('Joint one and two',ini,len(s.rows),flush=True)
