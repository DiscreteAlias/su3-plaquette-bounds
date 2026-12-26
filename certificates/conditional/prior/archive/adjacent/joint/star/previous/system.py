"""Rows of the proof. Each row must be nonnegative at the physical data.
The discovery script and the stand-alone verifier use the same rational rows.
"""
from spectrum import F,check,up,dn,sqrt_up,data,KNEE,RIGHT

class Row(tuple):
    def __add__(self,b):return Row(x+y for x,y in zip(self,b))
    def __sub__(self,b):return Row(x-y for x,y in zip(self,b))
    def __mul__(self,b):return Row(x*b for x in self)
    __rmul__=__mul__
    def __truediv__(self,b):return self*F(1,b)

labels="one q o a h f U Q z sigma ft fh".split()
I,q,o,a,h,f,U,Q,z,sigma,ft,fh=[Row(F(i==j) for i in range(len(labels))) for j in range(len(labels))]
p=I-4*q+o+a+2*h+3*f
s=4*q-2*(o+a)-3*h-4*f
v=I-q
A=h/4
C=a/4
J=A+C
O=A+o/2
gamma=F(103,100)
c=F(17,18)
def fraction(x):
    return 1-F(2,7)*max(0,x-KNEE)

def system(l,b,extra=False):
    t,T,r,R,m,M,n,N,eta,w,W,delta,Delta=data(l,b)
    g=up(T/6)
    G=up(T**2*(6/m+8/n)/18)
    S=(2*gamma-gamma**2)*p+2*gamma*r*z
    E=4*p-2*v+s/4
    check(not extra or l==b==6,"additional endpoint")
    bonus=F('.001537')*p if extra else 0*I
    rows={'p':p,'s':s-sigma,'hi':4*Q-s+sigma-fh-4*bonus,'circ':f-w*S-ft-fh-bonus}
    def row(key):
        if key in rows:return rows[key]
        tag,*params=key.split(':')
        par=list(map(F,params))
        if tag=='flat':
            x,=par
            check(0<=x<=1,'flat tangent')
            return U-(2*p-v+2*w*E/3+(2*x*(v-p)-x*x*v)/3)
        if tag=='factorial':
            j,=par
            check(j.denominator==1,'integer moment')
            return U-2*j*p/3+j*(j+1)*v/12
        if tag=='adj':
            x,=par
            return h-2*x*a+x*x*s
        if tag=='bulk':
            x,e=par
            check(e>0,'positive Young factor')
            err=(1-x)**2*p-x*(1-x)*s/2+x*x*o/2
            gain=p-(1+e)*x*x*(I-p-f-3*h/4-a/2-2*w*E/3)-(1+1/e)*err-o/9-h/18
            return z-3*w*gain
        if tag=='rot':
            x,u=par
            check(0<x<u,'rotated Gram weights')
            return z-(2*(p+s/4)-x*p-(p+s/4)/x-(s/4+o/2)/u)/(u-x)
        if tag=='split':
            x,=par
            check(x>0,'positive split')
            return (1+x)*g*ft+(1+1/x)*G*fh-w*c*c*sigma
        if tag=='wing':
            x,j=par
            check(x>=0 and 0<j<2*c,'high test weights')
            return Q-w*x*(2*c-j)*sigma+W*x*x*G*(sigma+12*(f-fh-3*ft/4-bonus))+x*g/j*ft
        if tag=='opp':
            d,k=par
            check(d>0 and k>0,'opposite weights')
            X,Y=3/t,6/m+8/n
            H=2*X/d+2*Y/(d+k)+2*X*X+2*X*Y/(1+k)+Y*Y/(1+2*k)
            gain=dn((54*t-1)**2/H)
            check(t>F(1,54) and 0<=gain<=k,'opposite surplus')
            return rows['circ']+d*h+k*rows['hi']-gain*o
        if tag=='mark':
            al,om,tau,weight=par
            check(al>=0 and 0<=om<=1 and tau>=0 and weight>0,'mark parameters')
            D=3*t+6*m+8*n
            Du=3*T+6*M+8*N
            B=3*t+tau*(6*m+8*n)
            Bu=3*T+tau*(6*M+8*N)
            tot=1+D+B/6
            upper=1+Du+Bu/6
            small=min(1,t*F(7,6),m*(1+tau/6),n*(1+tau/6))
            # A lower comparison for the seven-edge trials pays the exact contained contact.
            check(17*al*T*T<=2*tot and 18*small*(1+r)**2>=upper+17*al*T*T*R,
                  ('fusion',l,b,key))
            pre=dn(9*t**4*(2*om-om**2)*tot-17*al*om*W)
            # This coefficient is allowed to be negative, U is nonnegative.
            wing=dn(F(3,4)*(2*al*c-al*al*(g+G)))
            X=up(T*T*om*sqrt_up(1+Du))
            Y=up(T*T*om*sqrt_up(3*T))
            H2=up(T**4*om*om*Bu)
            bnd=up(T**2/min(m,n,t))
            rho=sqrt_up(max(gamma**2,al**2*bnd,2*al**2*(g+G)))
            rho2=sqrt_up(gamma**2+al**2*(18*g+2*bnd))
            # Costs for a common link, two common links, and pair-pair intersections.
            first=12*rho**2*A+X*rho*(272*A+56*J+6*O)+24*Y*rho*A+16*X*rho2*(C+J)
            pp=104*A+(352+168*weight+64*8)*J+(108+168/weight)*O+8*q
            second=X*X*pp+X*Y*(288*A+72*J+6*O)+30*H2*A
            return (q+(tau-1)*Q)/(4*w)-S-wing*sigma-pre*U+(first+second)/72
        raise ArithmeticError('unknown row '+key)
    return row,q+eta*Q,W

# Every coordinate, including Q and z, lies in [0,1]. This is the exact
# price of the uncancelled negative coefficients in a rounded dual.
def residual(l,b,weights,extra=False):
    row,cost,W=system(l,b,extra)
    for key,u in weights:
        check(u>0,'negative or zero multiplier')
        cost=cost-u*row(key)
    return cost[0]+sum(min(0,x) for x in cost[1:]),W

