"""Additional experiment outside the point claim: all-real channels with a nonzero mark."""
from check_point import C,OUT,read,tab,hist,bar,G
from envelope import spectral,GAIN,D
from itertools import product
from fractions import Fraction as F
from math import isqrt
from collections import Counter
import argparse

S=10**28
labels=[(0,0),(1,0),(0,1),(2,0),(0,2),(1,1)]
rev=[0,2,1,4,3,5]
def dim(i,j):
    return (i+1)*(j+1)*(i+j+2)//2
def channel(i,coarse,A,rem):
    p,q=labels[i]
    for r in ((p+1,q),(p-1,q+1),(p,q-1)):
        if min(r)<0:continue
        j=labels.index(r) if r in labels else 6
        if coarse:j=min(j,3)
        fac=F(S*dim(*r)**2,3*dim(p,q)**2)
        l=(fac*A[p,q]/(A[r]+rem)).__floor__()
        u=(fac*(A[p,q]+rem)/A[r]).__ceil__()
        assert 0<l<=u
        yield j,l,u
def negative(H,f,h,o,u,v):
    # Inspect the positive half-line via the Bernstein form of the cleared gap.
    G=H*D
    c=(4*u*v*G,4*D*((u+v)*G-u*v*(f+h)),D**2*(4*(G-u*f-v*h)+v*o),D**3*o)
    w=(3*c[0],c[1],c[2],3*c[3])
    stack=[(w,0,1)]
    while stack:
        (a,b,c,d),j,m=stack.pop()
        if min(a,b,c,d)>=0:continue
        assert m<2**90
        mid=a+3*b+3*c+d
        if mid<0:
            t=F(2*j+1,2*m)
            R=t/(1-t)
            gap=F(u,D)*R*f/(F(u,D)+R)+F(v,D)*R*h/(F(v,D)+R)-R*R*o/(4*(F(u,D)+R))-H
            assert gap>0
            return R,gap
        stack.append(((8*a,4*(a+b),2*(a+2*b+c),mid),j*2,m*2))
        stack.append(((mid,2*(b+2*c+d),4*(c+d),8*d),2*j+1,2*m))
    return None
def main(base):
    th,tl,A,rem=spectral(True)
    x=read(base/'evidence'/'conditional-point.json.gz')
    J,_=tab(8346,'J',C,G,bar,hist)
    seven,_=tab(26642,'seven',range(7),C,(0,2,1,4,3,5,6),lambda t:t)
    N=sum(x[j] for j in J.values())
    assert N==sum(x[j] for j in seven.values())
    for tag,L,coarse,ext,active in [('J',J,True,G,range(1,4)),('seven',seven,False,C,range(1,7))]:
        nums=range(3 if coarse else 6)
        W={i:list(channel(i,coarse,A,rem)) for i in nums}
        bad=Counter();tot=Counter();worst={}
        for i,j,g,k in product(nums,nums,ext,ext):
            if i==j==0:continue
            p=x[L[i,j,0,0,g,k]]
            f=sum(x[L[i,j,z,0,g,k]] for z in (1,2))
            h=sum(x[L[i,j,z,0,g,k]] for z in active if z>2)
            o=sum(x[L[i,j,z,t,g,k]] for z,t in product(active,repeat=2))
            assert min(p,f,h,o)>0
            low=high=0
            for sign,(u,v) in enumerate(GAIN[:2]):
                I,Jj=(i,j) if not sign else (rev[i],rev[j])
                y,z=(hist(g),hist(k)) if sign and coarse else (g,k)
                for (a,al,au),(b,bl,bu) in product(W[I],W[Jj]):
                    P=x[L[a,b,1,1,y,z]]
                    assert P>0
                    low+=isqrt(p*P*al*bl)
                    high+=1+isqrt(p*P*au*bu)
                lo=F(low,3*S*(1+sign))/th**2-p
                hi=F(high,3*S*(1+sign))/tl**2-p
                assert lo<=hi
                tot[sign]+=1
                if negative(lo,f,h,o,u,v) is None:continue
                fail=negative(hi,f,h,o,u,v)
                assert fail is not None, ('ambiguous',i,j,g,k,sign)
                R,t=fail
                bad[sign]+=1
                if sign not in worst or t>worst[sign][0]:worst[sign]=(t,(i,j,g,k),R)
        print(tag,'occupied case extensions (0 directed, 1 mean). Totals',dict(tot),'violations',dict(bad))
        for sign,(a,w,r) in worst.items():
            print('Example',tag,sign,w,'R=',r,'normalized support exceeding output budget by >',F((a*10**12/N).__floor__(),10**12))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('base',type=type(OUT),nargs='?',default=OUT.parents[2]/'cascade'/'delivery')
    main(p.parse_args().base.resolve())
