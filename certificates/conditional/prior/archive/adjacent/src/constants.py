"""Checks for all coefficients rounded outwards in model.py. No dependencies."""
from mixed import *
import model
from math import factorial

def hi(R,J):
    if R==J or R==J[::-1]:return F(1)
    return (A[R]+TA)*dim(J)/(A[J]*dim(R))
def spectrum(R):
    r=[]; m=[]; u=[]
    for dual in [False,True]:
        js=list(step(R,dual))
        r.append(max(hi(R,j) for j in js))
        m.append(sum(F(dim(j),3*dim(R))*hi(R,j) for j in js))
        u.append(F(sum(A[j] for j in js),1)/(A[R]+TA))
    return max(r),max(m),min(u)
def lamlo(R):
    return A[R]/(dim(R)*(A[VAC]+TA))
def verify():
    check(T_LO>F('.42253') and GAP_LO/6>F('.15355'),'parameters')
    check(9*T_LO**4>F('.2868') and 1/(9*T_LO*T_LO)<F('.623'),'tangent')
    for j,weight in [(1,5121516),(3,22740),(5,116800)]:
        R=model.L[j]
        check(dim(R)**2*lamlo(R)**6>F(weight,10**8),('loop',j))
    check(4*lamlo((2,0))>F('.543') and F(64,9)*lamlo((1,1))>F('1.15'),'projection')
    # Both orientations of the fundamental. For d>=4 pair k=0,1 with k=2,3.
    check(2*(2-3*T_HI)>3*T_HI and (3-3*T_HI)/2>3*T_HI-1,'pairing')
    directed_low_degrees()
    # The vacuum values are exact equalities. For d>=5 the two
    # pure second factorial moments minus the first are >= d^2/2-2d.
    mu6=2*(A[2,0]+TA)/A[VAC]
    mu8=(A[1,1]+TA)/A[VAC]
    check(mu6<F(5,2) and mu8<F(19,10),'higher constants')
    for d in range(1,5):
        for j in range(d+1):
            R=(d-j,j)
            u=lambda T:sum(n*A[x] for x,n in fusion(R,T).items())/(A[R]+TA)
            check(u((2,0))+u((0,2))>mu6 and u((1,1))>mu8,('higher',R))
    check(3*T_LO*F(5,2)-1>mu8,'adjoint tail')
    for i,R in enumerate(model.L[:6]):
        r,m,u=spectrum(R)
        check(g_bounds(R)[0]>=F(model.E[i],10000),('energy',R))
        check(m*m<=F([561,580,580,640,640,600][i],100),'m squared')
        check(r<=F([2367,3108,3108,3879,3879,3361][i],1000),'r coarse')
        check(m<=F([2367,2406,2406,2528,2528,2447][i],1000),'m coarse')
        check(u>=F([1267,1643,1643,2020,2020,2162][i],1000),'u coarse')
        js=list(step(R,False))
        check(max(hi(R,J) for J in js)<=F([236669,310773,260405,387827,281564,336025][i],100000),('r',i))
        check(sum(F(dim(j),3*dim(R))*hi(R,j) for j in js)<=F([236669,240516,236170,252701,240001,244652][i],100000),('m',i))
        for J in js:
            j=model.L.index(J) if J in model.L else 6
            check(j in model.Fused[i],('fusion',i,j))
            table=[{1:2367},{2:1000,3:3108},{0:423,5:2605},{5:838,6:3879},{2:322,6:2816},{1:385,4:1194,6:3361}]
            check(hi(R,J)<=F(table[i][j],1000),('output',i,j))
            if i<=2:
                v=F(dim(J),3*dim(R))*hi(R,J)
                check(v<=F([{1:236669},{2:33334,3:207182},{0:4695,5:231500}][i][j],100000),('split',i,j))
    check(18*T_LO**6>F('.10243032') and GAP_LO/(6*T_HI)>F('.3634'),'circulation')
    check(3*T_LO**5>F('.0404') and T_LO**4>F('.0318') and
          T_LO**4*(6*lamlo((2,0))+8*lamlo((1,1)))>F('.0673'),'filter')
    check(9*T_LO**4/F('2.52701')**2>F('.0449'),'vacant spectator')
    cut=35
    for d in range(3,cut):
        for j in range(1+d//2):
            R=d-j,j
            r,m,u=spectrum(R)
            g=g_bounds(R)[0]
            extra=g-F('2.9921')
            check(extra>=0,('upper bin',R))
            # Rational rounding with ample margin avoids excessive denominator sizes.
            r,m,u=up(r),up(m),down(u)
            for h in (65,75,80,85,90,95,100):
                s=F(h,1000)
                check(2*s*(T_LO+GAP_LO*g/6)-s*s*m*m>=0,('rotate',R,h))
            z=(r*r+m*m)/2
            for h in (40,50,60,65,70,75):
                s=F(h,1000)
                check(F('1.15')*(2*s/r-s*s*z+F('.08'))+extra/10>=0,('projection',R,h))
            for h in (42,55,65,75,87):
                s=F(3*h,1000)
                check(F('.42253')*(2*s*u-s*s*z)+extra/2+F('.10')>=0,('sec',R,h))
    check((cut-6*T_HI)/GAP_HI>F('2.9921'),'high degree')
    rem=F(9*(cut+1)**2*6**cut,factorial(cut))/(1-F(6*(cut+2)**2,(cut+1)**3))
    check(rem<F('0.000000003'),'tail moment')
    # The coefficients multiplying these tails in the three families.
    check(rem*F('.1')**2<=F('1e-10') and rem*F('1.15')*F('.075')**2<=F('1e-9')
          and rem*F('.42253')*F('.261')**2<=F('1e-9'),'row remainders')
    err=F(0)
    alpha=F('.075')
    for d in range(cut):
        for i in range(d+1):
            R=d-i,i
            r,m,u=spectrum(R)
            if d<=20:
                check(9*T_LO**2*(2*alpha*u/3-alpha**2*m*m)>F('.0512'),('tag',R))
            else:
                err+=dim(R)*(A[R]+TA)/A[VAC]*(F('.0512')+9*T_HI**2*alpha**2*m*m)
    err+=rem*(9*T_HI**2*alpha**2+F('.0512')/(9*36**2))
    check(err<F('1e-9'),'tag tail')
    print('PASS. Directed, higher, occupied, rotation, projection and tail bounds.')
if __name__=='__main__':
    verify()
