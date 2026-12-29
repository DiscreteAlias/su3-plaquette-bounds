"""Deleted star. Haar link followed by reflection of three-link staples."""
from proved import alphas,baseidx,bar,F,ceil
def coord(*t):
    assert len(t)==6
    x,y,*s=t
    u=0
    for i in (x,bar[y],*s):u=7*u+i
    ix,n=baseidx()
    k=int(ix[u])
    assert k!=1523
    return 4735+k,int(n[k])
def entries(j):
    return coord(0,0,0,0,0,0),coord(j,bar[j],0,0,0,0),coord(j,0,bar[j],0,0,0)
def sdrow(j,p,d,scale=10**12):
    assert j in (1,3,5) and type(p)==type(d)==int and d>0
    t=F(p,d)
    c=alphas()[j][1]
    coeff=(4*t*t*c*c,1+4*t*t,8*t*t-8*t)
    return {k:ceil(q.numerator*scale,q.denominator*n)for (k,n),q in zip(entries(j),coeff) if q}
def sdrows(spec):return [sdrow(*v)for v in spec]
def sdspec():
    return [(j,p,10**7) for j in (1,3,5) for p in sorted(set(int(10**(n/10)+0.5) for n in range(68)))]
def sddet(z,j):
    v,o,a=(F(int(z[k]),n) for k,n in entries(j))
    return tuple(4*a*a/(o*(c*c*v+o+2*a))for c in alphas()[j][::-1])
