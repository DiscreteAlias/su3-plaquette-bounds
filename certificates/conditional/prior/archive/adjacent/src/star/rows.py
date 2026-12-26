"""Rational rows of the shared-edge certificate. Every row is >=0 on the cut law."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'previous'))
import system as old
from spectrum import F,check,dn,up,data
from system import Row
from functools import lru_cache

def pad(r):
    return Row(tuple(r)+(F(0),)*(N-len(r)))

def counts(total,k):
    if k==1:yield (total,);return
    for i in range(total+1):
        for part in counts(total-i,k-1):yield (i,)+part
grid=tuple(counts(4,7))
N=len(old.labels)+1+len(grid)
I,q,o,a,h,f,U,Q,z,sigma,ft,fh,h1,*P=[Row(F(i==j) for i in range(N)) for j in range(N)]
names=old.labels+['h1']+['P%d%d%d%d%d%d%d'%x for x in grid]
zero=0*I
p,s,v=map(pad,(old.p,old.s,old.v))
def vec(coeff): return Row((F(0),)*(N-len(grid))+tuple(coeff))
def moment(fn):return vec(fn(*t) for t in grid)
eqs=[moment(lambda i,j,k,*rest:1)-v,moment(lambda i,j,k,*rest:i)-4*p,
     moment(lambda i,j,k,*rest:j)-2*sigma,moment(lambda i,j,k,*rest:k)-sigma,
     moment(lambda i,j,k,*rest:i*(i-1))-12*U,
     moment(lambda *t:t[3])-2*o,moment(lambda *t:t[4])-2*a,moment(lambda *t:t[5])-h]

@lru_cache(None)
def shapes(x,y,c):
    def coef(i,j,k,u,v,h,l):
        d=1+x*i+y*j+c*k
        ni=i/(d-x) if i else F(0)
        nj=j/(d-y) if j else F(0)
        nk=k/(d-c) if k else F(0)
        sm=ni+nj+nk
        return (ni,ni*(i-1),ni*(i-1)**2,nj,nk,sm*u/18,sm*v/18,sm*h/18)
    return tuple(vec(v) for v in zip(*(coef(*g) for g in grid)))
@lru_cache(None)
def site(slope):
    # Two opposite failures with the two transverse paths vacant.
    return moment(lambda i,j,k,*rest:
           F(i==4)*slope**2-F(i==3 and j+k==0)*slope/2+F(i==2 and j+k==0)/2)
nc=moment(lambda i,j,k,*t: F(i*k,12))
def system(l,b,extra=False):
    check(F('4.8')<=l<=b<=6,'range')
    prior,cost,W=old.system(l,b,extra)
    t,T,r,R,m,M,n,N8,eta,w,W,d,D=data(l,b)
    H=dn(t**4*(6*m+8*n)); HH=up(T**4*(6*M+8*N8))
    L=dn(3*t**5); LL=up(3*T**5)
    S=dn(t**4); SS=up(T**4)
    Z=F(103,100)*F(97,100)*p+F(206,100)*r*z
    bonus=(F('.001537') if extra else 0)*p
    stock=4*Q-s+sigma-fh-4*bonus
    available=f-w*Z-ft-fh-bonus
    def row(key):
        tag,*args=key.split(':')
        par=list(map(F,args))
        if tag=='site':
            i,b0=par
            check(i==0,'site class')
            return site(b0)
        if tag=='plane':
            xx,e,beta0=par
            # The opposite arm gives a site-reflected square of the leg failure.
            save=2*beta0*(v-p-s/4)-beta0**2*v
            return pad(prior('bulk:'+str(xx)+':'+str(e)))-w*(1+e)*xx**2*save
        if tag=='reject':
            xx,e=par
            check(e>0,'bulk weight')
            err=(1-xx)**2*p-xx*(1-xx)*s/2+xx*xx*o/2
            J=p+s/2+o/2-U-nc
            gain=p-(1+e)*xx*xx*J-(1+1/e)*err-o/9-h/18
            return z-3*w*gain
        if tag=='propagate':
            check(not par and extra, 'endpoint only')
            return s-sigma-12*F('.001537')*(U-h/128)
        if tag=='coh':
            check(not par,'arguments')
            return h-h1
        if tag=='filter':
            k,c=par
            check(1<=k<=3 and 0<=c<=F(3,2),'filter')
            return ft+k*fh+c*h1-(L+k*H+c*S)*sigma
        if tag=='rate':
            e,=par
            check(e>0,'Young factor')
            return (1+e)*ft+(1+1/e)*T*(6/m+8/n)/1200*fh-L*F(37,30)**2*sigma
        if tag=='op':
            u,bb=par
            check(u>0 and bb>0,'opposite cost')
            x,A,B=3/t,6/m,8/n
            cost=max(2*B/(u+bb)+2*x*x+2*x*A/(1+bb)+(A*A+B*B)/(1+2*bb),2*x/u+2*A/(u+bb)+2*x*B/(1+bb)+2*A*B/(1+2*bb))
            gain=dn((54*t-1)**2/cost)
            check(0<gain<=bb,'opposite gain')
            return available+u*(h-h1)+bb*stock-gain*o
        if tag=='star':
            x,y,c,g,al,ba,bc,lam,ge,ac=par
            # N, A, C slopes. The central gap singlet and the adjacent gap singlet differ.
            check(4*min(x,y,c)>-1 and min(g,ge)>=0 and min(al,ac)>0 and 0<=ba<=F(3,2)
                  and 0<=bc<=F(3,2) and 0<lam<1,'star parameters')
            # Bound the marked metric on the fundamental output from above.
            lhs=q-Q+x*sigma+2*(y*a+c*o)+2*max(0,-y,-c)*stock
            gain=8*g*w*(p+r*z)+24*ge*w*U+2*(2*al*(L+H+ba*S)+ac*(L+H+bc*S))*sigma
            vn,vd,ve,va,vc,mo,ma,mh=shapes(x,y,c)
            diag=W*(g*g*vn+2*g*ge*vd+ge*ge*ve)+al*al*(LL+HH+ba*ba*SS)*va+ac*ac*(LL+HH+bc*bc*SS)*vc
            rho=max((g+2*ge)**2*W,2*ac*ac*8*SS*N8/lam,18*max(al,ac)**2*T**5)
            check(M<=T and N8<=T,'adjacent channel bound')
            ra=18*al*al*ba*ba*SS
            rc=2*ac*ac*bc*bc*SS/(1-lam)
            mixed=rho*mh+ra*ma+rc*mo
            return lhs-gain+diag+mixed
        return pad(prior(key))
    return row,pad(cost),W

def residual(l,b,weights,extra=False):
    row,cost,W=system(l,b,extra)
    for key,u in weights:
        if key.startswith('eq'):
            idx=int(key[2:])
            check(0<=idx<len(eqs),'equality')
            line=eqs[idx]
        else:
            check(u>0,'negative or zero inequality multiplier')
            line=row(key)
        cost=cost-u*line
    return cost[0]+sum(min(0,x) for x in cost[1:]),W
