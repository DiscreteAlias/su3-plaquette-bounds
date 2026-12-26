"""Exact six-block certificate for the short Wilson SU(3) argument at beta=6.

Run with standard Python 3.10+ and assertions enabled.  No optimizer or
external coefficient tables are needed.  The trial inequalities and the
reflection argument are analytic inputs, detailed in geometry.md.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import factorial

if not __debug__:
    raise RuntimeError("This verifier requires assertions.")


def wilson_bounds(N=55):
    # Laurent arithmetic on diag(X,Y,(XY)^(-1)).  Weyl numerators select
    # multiplicities in a strictly dominant chamber, not weight multiplicities.
    poly={}
    for p in permutations((2,1,0)):
        inversions=sum(p[i]<p[j] for i in range(3) for j in range(i+1,3))
        poly[p[0]-p[2],p[1]-p[2]]=(-1)**inversions
    labels=[(a,b) for a in range(6) for b in range(6-a)]
    A={i:Q() for i in labels}
    B=A.copy()
    letters=((1,0),(0,1),(-1,-1),(-1,0),(0,-1),(1,1))
    for n in range(N+1):
        assert sum(v*i*j*(i-j)//2 for (i,j),v in poly.items()
                   if i>j>0) == 6**n
        assert all(v>=0 for (i,j),v in poly.items() if i>j>0)
        for a,b in labels:
            m=poly.get((a+b+2,b+1),0)
            assert m==0 or a+b<=n
            A[a,b]+=Q(m,factorial(n))
            B[a,b]+=Q(m*n,factorial(n))
        if n==N:
            break
        temp=defaultdict(int)
        for (i,j),v in poly.items():
            if v:
                for k,l in letters:
                    temp[i+k,j+l]+=v
        poly=temp

    first=Q(6**(N+1),factorial(N+1))
    tail_a=first/(1-Q(6,N+2))
    tail_b=(N+1)*first/(1-Q(6,N+1))
    def nu(k):
        return B[k]/(A[k]+tail_a), (B[k]+tail_b)/A[k]
    trivial,fundamental=(0,0),(1,0)
    n0, n1 = nu(trivial), nu(fundamental)
    higher=min([Q(6)] + [nu(k)[0] for k in labels if sum(k)>=2])
    assert n0[1]<n1[0] and n1[1]<higher
    assert all(A[a,b]==A[b,a] and B[a,b]==B[b,a] for a,b in labels)
    tmin=A[fundamental]/(3*(A[trivial]+tail_a))
    tmax=(A[fundamental]+tail_a)/(3*A[trivial])
    deltamin=(n1[0]-n0[1])/6
    deltamax=(n1[1]-n0[0])/6
    deltahmin=(higher-n0[1])/6
    assert tmin>Q('.42253173964998') and deltamin>Q('.15355173892809')
    assert deltamax/tmin<Q('.363408767956')
    assert deltahmin>Q('.29845358389722')
    assert deltahmin>Q('1.9436')*deltamax
    return tmin,tmax,deltamin,deltahmin


# Entries are T000,T001,T002,T011,T012,T022,T111,T112,T122,T222.
# For each index 0..4 the PSD trial is a(ell,1) M (ell,1)^T.
# There is no cost on the final PSD block beyond its diagonal signs.
blocks=((0,1,2),(1,3,4),(2,4,5),(3,6,7),(4,7,8),(5,8,9))
trials=tuple((Q(k),Q(ell)) for k,ell in (
    ('.303640042231','-.176163694278'),
    ('.510044648792','-.260695784710'),
    ('.159316329726','-.385779323634'),
    ('1.194185699252','.266820026107'),
    ('.343893944297','-.272998629839')))
lower=Q('.20454518')
wmin,wmax,rhomin=map(Q,('.102430320502','.102430320503','.363408767955'))
alpha,L=map(Q,('.363861510740','1.054412546709'))
eta,K=map(Q,('.431593308247','1.011849253454'))


def residual(t):
    r,x,z,c,b,d,e,g,h,j=t
    p,S,O=r+2*x+z,x+2*c+b,z+2*b+d
    A,B,F=c+2*e+g,b+2*g+h,d+2*h+j
    N=p+4*S+2*O+4*A+4*B+F
    q=S+O+2*A+3*B+F
    D=x+z

    def gain(l):
        return wmin*((2*l-l*l)*p+2*l*rhomin*D)

    square=F-gain(L)
    mark=q-4*gain(K)+12*wmax*K*K*B
    cost=alpha*square+eta*mark
    for (a0,a1,a2),(k,ell) in zip(blocks,trials):
        cost+=k*(ell**2*t[a0]+2*ell*t[a1]+t[a2])
    return q-lower*N-cost


def show(x,places=14):
    scale=10**places
    n=int(x*scale//1)
    return f"{n//scale}.{n%scale:0{places}d}"


if __name__=='__main__':
    tmin,tmax,deltamin,deltahmin=wilson_bounds()
    assert 0<wmin<18*tmin**6<=18*tmax**6<wmax
    assert 0<rhomin<deltamin/tmax
    assert 0<=L<=2 and 0<=K<=2 and min(alpha,eta)>0
    assert all(k>0 for k,ell in trials)
    columns=[tuple(Q(i==j) for i in range(10)) for j in range(10)]
    prices=[residual(t) for t in columns]
    # T111 is signed.  Extract its contribution as (price/2)*(c+2e+g).
    assert prices[6]/2>Q(1,10**9)
    prices[3]-=prices[6]/2
    prices[7]-=prices[6]/2
    prices[6]=Q()
    assert all(v>Q(1,10**9) for j,v in enumerate(prices) if j!=6)
    # At least one unsigned mass is nonzero: otherwise e^2<=cg gives e=0,
    # impossible since N=1.
    umin=tmin+deltamin*lower
    assert umin>Q('.45394000')
    print("Lower enclosures for t, delta, delta_higher:",
          *[show(v) for v in (tmin,deltamin,deltahmin)])
    print("Coefficient of c+2e+g:",show(residual(columns[6])/2,15))
    print("Other residuals (r x z c b d g h j) rounded down:")
    print(*(show(v,15) for i,v in enumerate(prices) if i!=6))
    print("q >",show(lower,8),"and u_L(6) >",show(umin,12))
    print("PASS")
