"""Cube reflection improvement of the SHORT proof. Fraction arithmetic, Python 3.10+.
Does not use the original LP, its output, or its scalar coefficient tables.
"""
from fractions import Fraction as F
from collections import defaultdict
from math import factorial
if not __debug__:raise RuntimeError("Assertions required")
N=60
U={(0,0):1}
a=defaultdict(F)
b=defaultdict(F)
for i in range(N+1):
    assert sum(m*(p+1)*(q+1)*(p+q+2)//2 for (p,q),m in U.items())==6**i
    v=defaultdict(int)
    for (p,q),m in U.items():
        if p+q<4:
            a[p,q]+=F(m,factorial(i))
            b[p,q]+=F(i*m,factorial(i))
        for j,k in [(0,1),(-1,0),(1,-1),(1,0),(0,-1),(-1,1)]:
            if min(p+j,q+k)>=0:v[p+j,q+k]+=m
    U=v
first=F(6**(N+1),factorial(N+1))
A=first/(1-F(6,N+2))
B=(N+1)*first/(1-F(6,N+1))
def nu(x):return b[x]/(a[x]+A),(b[x]+B)/a[x]
zero=0,0
fund=1,0
n,m=nu(zero),nu(fund)
assert m==nu((0,1)) and n[1]<m[0] and m[1]<4
assert len(a)==10
assert all(nu(x)[0]>m[1] for x in a if sum(x) in (2,3))
tlo,thi=a[fund]/(3*(a[zero]+A)),(a[fund]+A)/(3*a[zero])
dlo,dhi=(m[0]-n[1])/6,(m[1]-n[0])/6
wl,wh=18*tlo**6,18*thi**6
rl,rh=dlo/thi,dhi/tlo
assert wl>0 and rl>0
def lower(x,places=14):
    k=10**places
    n=(x*k)//1
    return str(n//k)+'.'+str(n%k).zfill(places)
def values(x):
    p,s,o,a,h,f,D=x
    S=s/4; O=o/2
    q=(s+2*o+2*a+3*h+4*f)/4
    k,u,v,c=map(F,['0.736','1.22','1.49','1.056'])
    # Supporting rows, in order cube, rotated Cauchy, square, four marks.
    cube=D-k*S+k*k*O/(4*(1-k))
    rotated=u*(p-D)+(p+S)/u+v*D+(S+O)/v-2*(p+S)
    gain=wl*((2*c-c*c)*p+2*c*rl*D)
    square=f-gain
    mark=q-4*gain+3*wh*c*c*h
    return q,[cube,rotated,square,mark]
prices=list(map(F,['0.095764949049','0.231328929205','0.400704582501','0.402969666794']))
assert min(prices)>0
def residual(x):
    q,rows=values(x)
    return q-sum(i*j for i,j in zip(prices,rows))
# The simplex has six probabilities. D ranges from 0 to p.
V=[tuple(F(i==j) for i in range(7)) for j in range(6)]+[(F(1),)+(F(0),)*5+(F(1),)]
mins=[residual(v) for v in V]
qlo=min(mins)
ulo=tlo+dlo*qlo
print('Residuals over simplex vertices, rounded down:',list(map(lower,mins)))
print('q lower expression',lower(qlo),'u lower expression',lower(ulo))
assert qlo>F('0.19632575') and ulo>F('0.45267790')
assert 4*wh<F('0.409721282009') and 4*wl>F('0.409721282008')
# Rational point in a precisely limited relaxation. All tangents in the
# old square / four-mark comparisons hold since h=0 and the quadratic maximum
# occurs at c=1+rD/p. No claim about any other families.
x=list(map(F,['0.438','0.438','0.075','0','0','0.049','0.054']))
p,s,o,adj,h,f,D=x
S,O=s/4,o/2
q,rows=values(x)
assert sum(x[:6])==1 and 0<=D<=p
assert p*O>=S*S
X=(p-D)*(p+S);Y=D*(S+O);Z=(p+S)**2-X-Y
assert Z<=0 or 4*X*Y>=Z*Z
assert wh*(p+rh*D)**2<=f*p and q==4*f
assert q==F('0.196') and q<qlo
assert D<S and (S-D)**2>D*O and rows[0]<0
print('Old scalar control q',q,'passes all named pre-cube comparisons.')
print('New linear row at that point:',rows[0],'< 0')
print('PASS. This is a short-proof floor, not the large-program result.')
