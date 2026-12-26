"""Two directed occupied-source tests of the spatial countermodel."""
from mixed import *
from math import isqrt

def square(x,y):
    # cyclic word (x,y,y,y). Since d(y)<=1, all the common high-spin
    # components on this plaquette are forced trivial by this event.
    z=(1+2*RHO)*sum(WEIGHTS.values())
    return sum((RHO if d else 1)*dist[x]*dist[y]**3
               for d,dist in enumerate(legs))/z

def sqrtup(z):
    return F(isqrt((z*10**30)//1)+1,10**15)

legs=[edge(3,i) for i in range(3)]
for R in [FUND,FUND[::-1]]:
    initial=square(R,VAC)
    print('source',R,'mass',float(initial))
    terms=[]
    for J in step(R,False):
        # w_RJ = d_J lambda_R / (3 d_R lambda_J)
        w=F(dim(J)**2,3*dim(R)**2)*(A[R]+TA)/A[J]
        after=square(J,FUND)
        terms.append(sqrtup(w*after/initial))
        print('  output',J,'mass',float(after))
    test=sum(terms)
    check(test**2 < 9*T_LO**5,'strict failure for the synthetic model')
    print('channel sum at most',float(test),'vs required',float(3*float(T_LO)**2.5))
print('PASS. Each occupied-source row excludes this mixed model.')
