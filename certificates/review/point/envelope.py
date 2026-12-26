"""Independent all-real support check via polynomial positivity."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial

GAIN=[(2965,5935),(3634,7063),(10000,10000),(0,10000)]
D=10000
def spectral(details=False):
    # Six triangular-lattice moves. Scale series by n!.
    n=62
    vac=(0,0)
    pos=(1,0)
    walk={vac:1}
    A=Counter();B=Counter()
    plus=[(1,0),(-1,1),(0,-1)]
    dirs=[(s*i,s*j) for i,j in plus for s in (-1,1)]
    for r in range(n+1):
        assert sum(c*(i+1)*(j+1)*(i+j+2)//2 for (i,j),c in walk.items())==6**r
        step=Counter()
        z=factorial(n)//factorial(r)
        for (i,j),c in walk.items():
            A[i,j]+=c*z
            B[i,j]+=c*z*r
            for a,b in dirs:
                if i+a>=0 and j+b>=0:step[i+a,j+b]+=c
        walk=step
    rem=F(6**(n+1),n+1)/(1-F(6,n+2))
    rem1=F(6**(n+1))/(1-F(6,n+1))
    lo=F(A[pos],3)/(A[vac]+rem)
    hi=(A[pos]+rem)/(3*A[vac])
    rho=((B[pos]+rem1)/A[pos]-6*lo)/(6*lo)
    th=F((10**24*hi).__ceil__(),10**24)
    tl=F((10**24*lo).__floor__(),10**24)
    rh=F((10**24*rho).__ceil__(),10**24)
    assert 0<tl<=lo<=hi<=th and 0<rho<=rh and F('0.409721282008')<72*tl**6
    for start,(u,v) in enumerate(zip(*GAIN[:2]),1):
        one=3*th*(1+F(u,D))
        mean=6*th*(1+F(v,D))
        vals=[];mvals=[]
        for d in range(start,12):
            for i in range(d+1):
                j=d-i
                den=A[i,j]+rem
                for s in (-1,1):
                    vals.append(sum(A[i+s*a,j+s*b] for a,b in plus)/den)
                mvals.append(B[i,j]/den)
        assert min(vals)>one and min(mvals)>mean and 12>mean
        for k in (0,1,2):
            assert (12-k)*(11-k)*(k+4-one)>(one-k)*(k+1)*(k+2)*(k+3)*(k+4)
    print('Independent spectral constants (degree walks n<=62). t in',tl,th,'rho upper',rh)
    return (th,tl,A,rem) if details else (th,rh)
def certify(coeff):
    # Homogenize on R=t/(1-t). If the constant vanishes divide out R.
    if coeff[0]==0:coeff=coeff[1:]
    n=len(coeff)-1
    w=tuple(a*factorial(i)*factorial(n-i) for i,a in enumerate(coeff))
    stack=[(0,w)]
    deepest=0
    while stack:
        d,a=stack.pop()
        assert a[0]>0 and a[-1]>0 and d<96, (a,coeff)
        deepest=max(d,deepest)
        if min(a)>0:continue
        tab=[a]
        while len(tab[-1])>1:
            r=tab[-1]
            tab.append(tuple(j+k for j,k in zip(r,r[1:])))
        # Split at half using de Casteljau, retaining one common positive scale.
        left=tuple(x[0]<<(n-i) for i,x in enumerate(tab))
        right=tuple(x[-1]<<(n-i) for i,x in enumerate(tab))[::-1]
        stack.extend(((d+1,left),(d+1,right)))
    return deepest
def checkpack(x,N,J,seven,G,k):
    t,rho=spectral()
    ids={}
    sf=Counter();sh=Counter()
    for g,h in product(G,repeat=2):
        p=J[0,0,0,0,g,h]
        if p not in ids:ids[p]=44482+2*len(ids)
        i=ids[p]
        assert k['DC',0,p]==i and k['DC',1,p]==i+1
        assert 0<x[i] and 0<x[i+1] and x[i]+x[i+1]<x[p]
        sf[g[0],h[0]]+=x[i]
        sh[g[0],h[0]]+=x[i+1]
    assert len(ids)==119
    assert sum(sf.values())+sum(sh.values())==x[k['old','z']]
    maxd=0
    for tag,L,ext,active in [('J',J,G,range(1,4)),('seven',seven,range(4),range(1,7))]:
        a=b=0
        for g,h in product(ext,repeat=2):
            source=L[0,0,0,0,g,h]
            p=x[source]
            f=sum(x[L[0,0,j,0,g,h]] for j in (1,2))
            high=sum(x[L[0,0,j,0,g,h]] for j in active if j>2)
            other=sum(x[L[0,0,i,j,g,h]] for i,j in product(active,repeat=2))
            assert min(p,f,high,other)>0
            A,B=(x[ids[source]],x[ids[source]+1]) if tag=='J' else (sf[g,h],sh[g,h])
            assert 0<A+B<p
            for no,(u,v) in enumerate(GAIN):
                gain=u*A+v*B
                coeff=[4*u*v*gain,4*D*((u+v)*gain-u*v*(f+high)),
                       D**2*(4*(gain-u*f-v*high)+v*other),D**3*other]
                maxd=max(maxd,certify(coeff))
                a+=1
                if no>=2:continue
                plus=x[L[1,1,1,1,g,h]]
                minus=x[L[2,2,2,2,g,h]] if no else plus
                # 6t^3(p+G) < sqrt(p) (sqrt(P+) + sqrt(P-)).
                z=36*t**6*(p+F(gain,D))**2-p*(plus+minus)
                assert z<0 or z*z<4*p*p*plus*minus
                b+=1
        print(tag,'all-real support checks',a,'exact sign/mean pairing checks',b)
    print('Maximum cubic subdivision depth',maxd,'. Ordered D_F,D_H in raw units',sum(sf.values()),sum(sh.values()))
    matter=lambda e,c,a,b:sum(x[J[e,c,a,b,g,h]] for g,h in product(G,repeat=2))
    A=range(1,4)
    p=matter(0,0,0,0)
    S=sum(matter(0,0,0,b) for b in A)
    O=sum(matter(0,0,a,b) for a,b in product(A,repeat=2))
    fc=sum(matter(j,j,j,j) for j in (1,2))
    q=sum(x[i] for word,i in J.items() if word[0] in (1,2))
    g=sum(matter(0,j,j,j) for j in (1,2))
    z=sum(sf.values())+sum(sh.values())
    i,j=(p-z)*(p+S),z*(S+O)
    w=18*t**6*(p+rho*z)**2
    assert 0<z<p and z*O>(S-z)**2
    assert 4*i*j>((p+S)**2-i-j)**2
    assert fc*p>w and q*(6*p-g)>24*w
    print('Legacy scalar inequalities strict, including the all-scale trial envelopes.')
    return sum(sf.values()),sum(sh.values())
