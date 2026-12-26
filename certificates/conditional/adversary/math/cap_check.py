"""Exact cap coefficients at six via mixed moments, using no archive code."""
import math
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
if not __debug__: raise RuntimeError("Run without -O")
fac=math.factorial
N=60
@lru_cache(None)
def shapes(n):
    out={}
    for c in range(n//3+1):
        for b in range(c,(n-c)//2+1):
            a=n-b-c
            h,r=divmod(fac(n)*(a-b+1)*(a-c+2)*(b-c+1),fac(a+2)*fac(b+1)*fac(c))
            assert r==0
            out[a-b,b-c]=h
    assert sum(z*(p+1)*(q+1)*(p+q+2)//2 for (p,q),z in out.items())==3**n
    return out
@lru_cache(None)
def moment(k,l):
    if k<l:return moment(l,k)
    if (k-l)%3:return 0
    a=shapes(k)
    return sum(a[r]*v for r,v in shapes(l).items())
@lru_cache(None)
def coeff(i,j):
    """Integral of x^i y^j exp(x+y), Taylor series through total order N."""
    if i<j:return coeff(j,i)
    return sum(math.comb(n,k)*moment(i+k,j+n-k)*(fac(N)//fac(n)) for n in range(N+1) for k in range(n+1) if (i-j+2*k-n)%3==0)
def product_poly(a,b):
    t=Counter()
    for (i,j),u in a.items():
        for (k,l),v in b.items():t[i+k,j+l]+=u*v
    return {ij:z for ij,z in t.items() if z}
@lru_cache(None)
def complete(p):
    if p<0:return {}
    if p==0:return {(0,0):1}
    v=Counter(product_poly(complete(p-1),{(1,0):1}))
    v.subtract(product_poly(complete(p-2),{(0,1):1}))
    v.update(complete(p-3))
    return {ij:z for ij,z in v.items() if z}
def ch(p,q):
    """Jacobi-Trudi for shape (p+q,q,0)."""
    a=Counter(product_poly(complete(p+q),complete(q)))
    a.subtract(product_poly(complete(p+q+1),complete(q-1)))
    t={ij:z for ij,z in a.items() if z}
    assert sum(3**(i+j)*v for (i,j),v in t.items())==(p+1)*(q+1)*(p+q+2)//2
    return t
def at(R,T=(0,0)):
    p,q=R
    return sum(v*coeff(i,j) for (i,j),v in product_poly(ch(q,p),ch(*T)).items())
err=Q(6**(N+1),N+1)/(1-Q(6,N+2)) # fac(N) scaled
F=(1,0); B=(0,1); U=(2,0); V=(0,2); G=(1,1); I=(0,0)
def dim(R):
    p,q=R
    return (p+1)*(q+1)*(p+q+2)//2
rs=[(d-i,i)for d in range(22)for i in range(d+1)]
Av={r:at(r) for r in rs}
def v0lo(T):return at(I,T)/(Av[I]+err)
def v0hi(T):return (at(I,T)+dim(T)*err)/Av[I]
def lower(R,Ts):return sum(at(R,T) for T in Ts)/(Av[R]+err)
def upper(R,Ts):return (sum(at(R,T) for T in Ts)+sum(dim(T) for T in Ts)*err)/Av[R]
def trun(f,places=14):
    si=10**places
    k=int(f*si)
    return f"{k//si}.{k%si:0{places}d}"
def coef(R,Ts):return lower(R,Ts)/sum(v0hi(T) for T in Ts)-1
# Coefficients for the cap oriented outwards. An insertion that creates
# a positive output multiplies the DUAL character of the outward cap.
gains={
 (F,):"29659487 43022266 59433848 92629374 70634595 88332215",
 (F,B):"36340876 36340876 76031611 76031611 70634595 108736869",
 (U,):"59433848 92629374 148345338 300118767 191550096 261110768",
 (U,V):"76031611 76031611 224232053 224232053 191550096 379244165",
 (G,):"70634595 70634595 191550096 191550096 176671852 331189822",
}
labels=(F,B,U,V,G)
def gain_table(Ts):return tuple(Q(int(n),10**8) for n in gains[Ts].split())
def grouped(Ts):
    v=gain_table(Ts)
    return min(v[0:2]),min(v[2:])
def check():
    print('Schur mixed moments, total order',N)
    for T in (F,U,G):
        lam=v0lo(T)/dim(T)
        print('lambda',T,trun(lam),trun(v0hi(T)/dim(T)),'single trial',trun(dim(T)**2*lam**6))
    for Ts in gains:
        z=gain_table(Ts)
        assert all(coef(R[::-1],Ts)>a for R,a in zip(labels,z))
        assert min(coef(R,Ts) for R in rs if sum(R)>=3)>z[-1]
        print('Outward label gains',Ts,*[trun(v,8) for v in z])
        print('Grouped F,H',*[trun(v,8) for v in grouped(Ts)])
        C=(1+z[-1])*sum(v0hi(T) for T in Ts)
        if Ts in ((F,),(U,)):
            h=(lambda k: k) if Ts==(F,) else (lambda k:max(0,Q(2*k*(k-3),3)))
            offset=4 if Ts==(F,) else 6
            assert h(offset)>C
            for k in range(offset):
                if h(k)>=C:continue
                l=22-k
                w=Q(fac(l)*fac(k),fac(l-offset//2)*fac(k+offset))
                assert w*(h(k+offset)-C)>C-h(k)
        elif Ts==(F,B):assert 22>C
        elif Ts==(U,V):assert Q(22*22,2)-2*22>C
        elif Ts==(G,):
            assert 22-2>C
            assert (2*(22-1)-1-C)*11>1+C
        else:raise RuntimeError
    d=grouped((F,))
    assert d[0]>Q('.2965') and d[1]>Q('.2965')+Q('.2970')
    p=grouped((F,B))
    assert p[0]>Q('.3634') and p[1]>Q('.3634')+Q('.3429')
    assert p[1]>Q('1.9436')*(upper(F,(F,B))/(v0lo(F)+v0lo(B))-1)
    print('PASS finite degrees 1..21, all tail inequalities, and directed, paired, derivative comparisons')
if __name__=='__main__':check()
