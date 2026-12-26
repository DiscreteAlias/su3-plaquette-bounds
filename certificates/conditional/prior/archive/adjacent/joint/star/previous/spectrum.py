"""Exact scalar checks for the conditional SU(3) comparison. No quadrature."""
from base.moments import (F, W, END, factorial, check, dn, up, sqrt_up,
                          constants, endpoint, lru_cache)

LEFT=F('4.6')
KNEE=F('4.8')
RIGHT=F(6)
def degree(d):
    return [(d-k,k) for k in range(d//2+1)]

def neigh(x,y):
    return [(max(i,j),min(i,j)) for i,j in
            [(x+1,y),(x,y+1),(x-1,y+1),(x+1,y-1),(x-1,y),(x,y-1)]
            if i>=0 and j>=0]

def dim(x,y):
    return (x+1)*(y+1)*(x+y+2)//2

polys={k:[step[k]*(factorial(END)//factorial(j)) for j,step in enumerate(W)]
       for d in range(11) for k in degree(d)}

@lru_cache(None)
def series(b):
    a,v=b.numerator,b.denominator
    powers=[a**j*(6*v)**(END-j) for j in range(END+1)]
    den=factorial(END)*(6*v)**END
    term=b**(END+1)/factorial(END+1)
    tail=term/(1-b/(END+2))
    out={}
    for k,row in polys.items():
        terms=[c*p for c,p in zip(row,powers)]
        lo=F(sum(terms),den)
        hi=lo+tail
        out[k]=(lo,hi,dn(F(sum(i*t for i,t in enumerate(terms)),den)/hi))
    return out

def spectrum():
    # A separate uniform mesh. Use monotone A and nu. S=1 is an identity.
    tmax=endpoint(RIGHT)[0][1][1]
    gap=F(10)
    check(F(4,10)>17*tmax/18,"large-degree comparison")
    for i in range(460,600):
        l,r=F(i,100),F(i+1,100)
        A,B=series(l),series(r)
        T=endpoint(r)[0][1][1]
        constants(l,r)  # also validates the fundamental slope on this grid
        for d in range(1,10):
            for s in degree(d):
                a,_,nu=A[s]
                for k in neigh(*s):
                    upper=B[k][1]*dim(*s)/(a*dim(*k))
                    margin=nu/r-upper/18-17*T/18
                    check(margin>0,("singlet subtraction",l,r,s,k))
                    gap=min(gap,dn(margin))
    print("140 spectral cells, minimum finite nontrivial margin >=",gap)

def data(l,r):
    (t,T),(z,Z),(m,M),(n,N),_,_,(delta,Delta)=constants(l,r)
    # For all degree >=5 the mean walk degree is at least 5.
    nu3=endpoint(r)[1][1][1]
    eta=dn((min([F(5)]+[series(l)[R][2] for d in range(2,5) for R in degree(d)])-nu3)/(nu3-l*t))
    check(nu3>l*t and eta>0 and m>0 and n>0 and z>0,"spectral inputs")
    w,W=dn(18*t**6),up(18*T**6)
    return t,T,z,Z,m,M,n,N,eta,w,W,delta,Delta

if __name__=='__main__':spectrum()
