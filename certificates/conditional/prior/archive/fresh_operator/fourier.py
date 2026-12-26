"""Independent beta=6 audit of the adjacent channel and filter constants.
Standard library. All decisions use integers or rational bounds.
The A_R values come from a Weyl alternant, with no tensor walk data.
"""
from fractions import Fraction as Q
from functools import cache
from math import factorial
from itertools import product

def ensure(flag, detail):
    if not flag: raise ArithmeticError(detail)

# The Laurent polynomial includes each exp(x+x^-1) through total degree N.
# Multiply by det(x_i^(3-j)), then identify triples of monomials differing
# by powers of x_1 x_2 x_3. The sum of omitted absolute coefficients is
# bounded by six times the absolute exponential tail at 6.
N = 108
factor = factorial(N)
b = [sum(factor // (factorial(l)*factorial(l+r)) for l in range((N-r)//2+1))
     for r in range(N+1)]
scale = factor**3
tail = Q(6 * 6**(N+1), factorial(N+1)) / (1-Q(6,N+2))
E = -(-scale * tail // 1)
def entry(j):
    return 0 if abs(j)>N else b[abs(j)]

def det(a,b,c,d,e,f,g,h,i):
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

@cache
def coeff(R):
    p,q=R
    mid=0
    for k in range(-N,N+1):
        x=p+q+k
        y=q+k-1
        z=k-2
        mid+=det(*(entry(i+j) for i in (x,y,z) for j in (0,1,2)))
    ensure(mid>E, ('small coefficient',R))
    return mid
def lo(R): return coeff(R)-E
def hi(R): return coeff(R)+E
def dim(R):
    p,q=R
    return (p+1)*(q+1)*(p+q+2)//2
def cas(R):
    p,q=R
    return Q(p*p+p*q+q*q+3*p+3*q,3)
def plus(R):
    p,q=R
    return tuple(z for z in ((p+1,q),(p-1,q+1),(p,q-1)) if min(z)>=0)
def minus(R): return tuple(j[::-1] for j in plus(R[::-1]))
O,F,M,A=(0,0),(1,0),(2,0),(1,1)
P=10**22
def floor(a,b):return Q(P*a//b,P)
def ceil(a,b):return Q(-(-P*a//b),P)
def ratio_lo(J,R):
    if J in (R,R[::-1]):return Q(1)
    return floor(lo(J)*dim(R),hi(R)*dim(J))
def ratio_hi(J,R):
    if J in (R,R[::-1]):return Q(1)
    return ceil(hi(J)*dim(R),lo(R)*dim(J))
def r_lo(Js,R):return floor(sum(map(lo,Js)),hi(R))
def r_hi(Js,R):return ceil(sum(map(hi,Js)),lo(R))
def m_hi(Js,R):
    return sum(Q(dim(J),3*dim(R))*ratio_hi(R,J) for J in Js)
def labels(low,high):
    return ((k-s,s) for k in range(low,high+1) for s in range(k+1))
def run():
    t,m,n=(ratio_lo(j,O) for j in (F,M,A))
    T,U,V=(ratio_hi(j,O) for j in (F,M,A))
    print('t,m,n',*(float(v) for v in (t,m,n)))
    ensure(2*(2-3*T)>3*T and Q(3-3*T,2)>3*T-1,'directed d>=4')
    # For K>=5, E(k(k-1)+l(l-1)-k-l)>=K^2/2-2K
    # and max(r_+,r_-)>=K/2.
    ensure(Q(5,2)>12*U and Q(15,2)*t-1>8*V,'higher d>=5')
    for R in labels(1,4):
        for step in (plus,minus):
            ensure(r_lo(step(R),R)>3*T, ('directed',R))
        symmetric=sum(sum(lo(y) for x in step(R) for y in step(x))
                      -sum(hi(y) for y in step(R)) for step in (plus,minus))
        adj=sum(lo(y) for x in plus(R) for y in minus(x))-hi(R)
        ensure(symmetric>12*U*hi(R) and adj>8*V*hi(R),('higher',R))
    print('directed fundamental, symmetric pair and adjoint crossing bounds pass')
    # Filter lower bounds by Star's normalization. The trivial block is exact.
    best1=(1000,); best2=(1000,); blocks=0
    for R in labels(1,33):
        rp,rm=r_lo(plus(R),R),r_lo(minus(R),R)
        RM=r_hi(minus(R),R)
        for J in minus(R):
            blocks+=1
            b,B=ratio_lo(J,R),ratio_hi(J,R)
            H=cas(J)-cas(R)-Q(4,3)
            sing=b/3
            rev=(2*rp+rm-3*B-3*H)/6
            sym=(4*rp-RM+3*b+3*H)/6
            adj=rm-B/3
            ensure(min(sing,rev,sym,adj)>=0,('mu signs',R,J))
            lhs=rev+(sym+adj)/20
            gap=lhs-37*T/30
            ensure(gap>0,('small-weight filter',R,J,gap))
            best1=min(best1,(gap,R,J))
            for k,h in product((1,3),(Q(0),Q(3,2))):
                gap=h*sing+t*rev+k*(m*sym+n*adj)-(T/3)*(h+3*T+k*(6*U+8*V))
                ensure(gap>0,('weighted filter',R,J,k,h,gap))
                best2=min(best2,(gap,R,J,k,h))
    lower34=Q(34*33,3*35)
    ensure(lower34/20>37*T/30,'filter d>=34')
    for k,h in product((1,3),(Q(0),Q(3,2))):
        ensure(min(t,k*m,k*n)*lower34>(T/3)*(h+3*T+k*(6*U+8*V)),('weighted d>=34',k,h))
    print('filter blocks',blocks,'nontrivial gaps',float(best1[0]),best1[1:],float(best2[0]),best2[1:])
    # The finite rotation comparison is used at every parallel spectator.
    alpha=Q(3,40)
    bias=Q('.0512')
    err=Q(0)
    best=Q(100)
    for R in labels(0,34):
        u=min(r_lo(plus(R),R),r_lo(minus(R),R))
        mm=max(m_hi(plus(R),R),m_hi(minus(R),R))
        if sum(R)<=20:
            gain=9*t*t*(2*alpha*u/3-alpha*alpha*mm*mm)
            ensure(gain>bias,('free-leg rotation',R,gain))
            best=min(best,gain)
        else:
            err+=Q(dim(R)*hi(R),lo(O))*(bias+9*T*T*alpha*alpha*mm*mm)
    D=35
    err+=bias*Q(6**D,factorial(D))/(1-Q(6,D+1))
    err+=9*T*T*alpha*alpha*9*(D+1)**2*Q(6**D,factorial(D))/(1-Q(6*(D+2)**2,(D+1)**3))
    ensure(err<Q('1e-9'),'rotation tail')
    print('rotated gain lower',float(best),'uniform error upper',float(err))
    # Check the prices of every additional row family.
    ceiling=max(m_hi(plus(R),R) for R in labels(0,2))
    for label,lower,c in [
        ('one fundamental',9*t**6,'0.05121516'),
        ('two fundamentals',18*t**6,'0.10243032'),
        ('one symmetric',36*m**6,'0.00022740'),
        ('one adjoint',64*n**6,'0.00116800'),
        ('all higher',72*m**6+64*n**6,'0.00162280'),
        ('both vacancies, one sign',9*t**4/ceiling**2,'0.0449'),
        ('single sign reversal',3*t**5,'.0404'),
        ('single sign higher',t**4*(6*m+8*n),'.0673'),
        ('single sign singlet',t**4,'.0318'),
        ('Young source',(37*t/30)**2,'.27'),
        ('signed split source',9*t**5,'.121'),
        ('two vacancies root source',9*t**4,'.2868')]:
        ensure(lower>Q(c),(label,c))
        print(label,'>',c,'lower ~',float(lower))
    for label,upper,c in [
        ('Young reversal',Q(4,9)/t**3,'5.9'),
        ('Young higher',(6/m+8/n)/(900*t*t),'.59'),
        ('signed split higher',T/m,'3.108')]:
        ensure(upper<Q(c),(label,c))
        print(label,'<',c,'upper ~',float(upper))
    for R,bounds in [(O,{F:'2.36669'}),(F,{F[::-1]:'.33334',M:'2.07182'}),
                     (F[::-1],{O:'.04695',A:'2.31500'})]:
        for J in plus(R):
            cost=Q(dim(J),3*dim(R))*ratio_hi(R,J)
            ensure(cost<Q(bounds[J]),('parallel split',R,J,cost))
    print('PASS at beta=6')
if __name__=='__main__':run()
