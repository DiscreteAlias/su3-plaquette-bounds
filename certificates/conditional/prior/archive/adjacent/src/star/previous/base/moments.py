"""SU(3) scalar enclosures. Only integers and rational arithmetic."""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from math import factorial, isqrt

def check(test,why):
    if not test: raise ArithmeticError(why)

def walk(n):
    a=Counter({(0,0):1}); w=[a]
    for j in range(1,n+1):
        b=Counter()
        for (x,y),v in a.items():
            for h,k in ((x+1,y),(x,y+1),(x-1,y+1),(x+1,y-1),(x-1,y),(x,y-1)):
                if h>=0 and k>=0:b[h,k]+=v
        check(sum((x+1)*(y+1)*(x+y+2)*v for (x,y),v in b.items())==2*6**j,
              "tensor dimension")
        a=b;w.append(a)
    return w

END=36
W=walk(END)
unit, fund, sym, adj, dec, mixed = labels=((0,0),(1,0),(2,0),(1,1),(3,0),(2,1))
sizes=(1,3,6,8,10,15)
SCALE=10**13

def dn(x):return F((x*SCALE)//1,SCALE)
def up(x):return -dn(-x)
def sqrt_up(x):
    check(x>=0,"squared norm")
    return F(1+isqrt((x*SCALE**2)//1),SCALE)

# Coefficients for A_R and beta A'_R evaluated as integer homogeneous polynomials.
C=[[a[x]*(factorial(END)//factorial(j)) for j,a in enumerate(W)] for x in labels]
@lru_cache(None)
def endpoint(b):
    b=F(b)
    check(3<=b<=6,"wrong range")
    u,v=b.numerator,b.denominator
    den=factorial(END)*(6*v)**END
    powers=[u**j*(6*v)**(END-j) for j in range(END+1)]
    # A_R has nonnegative coefficients <=1/j!. For beta A'_R, use j/j!.
    next_term=b**(END+1)/factorial(END+1)
    ta=next_term/(1-b/(END+2))
    tb=(END+1)*next_term/(1-b/(END+1))
    A=[];N=[]
    for row in C:
        z=[n*w for n,w in zip(row,powers)]
        a=F(sum(z),den)
        a1=F(sum(j*x for j,x in enumerate(z)),den)
        A.append((a,a+ta))
        N.append((dn(a1/(a+ta)),up((a1+tb)/a)))
    lam=[(dn(x/(d*A[0][1])),up(y/(d*A[0][0]))) for d,(x,y) in zip(sizes,A)]
    return lam,N

def constants(left,right):
    """Return enclosures for t, r, lambda_6, lambda_8, b_6, b_8, delta."""
    L,N=endpoint(left); H,M=endpoint(right)
    # Monotone means nu_R bound nu_R over each closed beta interval.
    # Slope comparison implies monotonic normalized coefficients.
    check(M[1][1]<4 and all(N[i][0]>M[1][1] for i in (2,3,4,5)),
          ("log slope",left,right))
    low=lambda i:dn(N[i][0]/right-H[1][1])
    high=lambda i:up(M[i][1]/left-L[1][0])
    t,T=L[1][0],H[1][1]
    d,D=low(1),high(1)
    check(d>0,"fundamental slope")
    return ((t,T),(dn(d/T),up(D/t)),(L[2][0],H[2][1]),(L[3][0],H[3][1]),
            (max(1,dn(low(2)/D)),up(high(2)/d)),(max(1,dn(low(3)/D)),up(high(3)/d)),(d,D))

def base():
    mu=[F(a[unit],6**j) for j,a in enumerate(W[:9])]
    check([a[unit] for a in W[:9]]==[1,0,2,2,12,30,130,462,1946],"base moments")
    vals=[]
    for k in range(4):
        y=sum(mu[j]*3**(j-k)/factorial(j-k) for j in range(k,9))
        a=9-k
        vals.append((y,y+mu[8]*3**a/factorial(a)/(1-F(3,a+1))))
    (c,Cc),(d,D),(e,E),(f,G)=vals
    t=F('.204'); r=F('1.8'); w=F('.0013')
    check(D/c<t and 3*E/d<2 and e/D>F('.575') and G/e<F('.5'),"base ratios")
    check(F('.575')/t-1>r and 18*t**6<w and 1-64*w>0,"rounded base")
    margin=-13-48*w+6*r*(1-64*w)+(1-F(260,9)*w)/(6*t*t)-F(32,3)*t*t
    check(margin>F('.2496'),"base rectangle")
    return margin

def original(b):
    # The original signed test (A-1-4wB)/w. Bound both signs at rational b.
    (t,T),(r,R),*_=constants(b,b)
    w=18*t**6; W=18*T**6
    check(64*W<1,"use only near first crossing")
    def val(x,y,z):
        return -13-48*z+6*y*(1-64*z)+(1-F(260,9)*z)/(6*x*x)-F(32,3)*x*x
    return val(T,r,W),val(t,R,w)

