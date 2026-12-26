"""Exact tests beyond the release relaxation on the final model point."""
from verifynew import *
from channels6 import events,chrow
from math import isqrt
from law import G
from collections import Counter
from itertools import product
def extra_tests(k,x,n,linked=False):
    for tag in ('J','seven'):
        bad=[]
        for idx,v in enumerate(events(k,tag)):
            i,j,p,S,O,t=v
            a=x[p];s=dot(S,x);o=dot(O,x)
            if not a:continue
            m=1000-isqrt(10**6*o//(o+4*s))if s else 0
            m=min(m,999)
            b=F(m,1000)
            D=b*s-b*b*o/(4*(1-b))
            if i==j==0:
                z=[m,max(1,min(1999,1000+int(F('296.5')*D/a)))]
            else:z=[m]+[max(1,isqrt(int(10**8*u*x[r]/a))) for r,u in t]
            r=chrow(None,v,z)
            if dot(r,x)<0:bad.append((F(dot(r,x),n*max(map(abs,r.values()))),idx,z))
        if bad:
            a,idx,z=min(bad)
            print('Unimposed choices',tag,len(bad),'negative. Worst scaled slack',float(a),'event index',idx,'choices',z)
        else:print('No extra directional cuts found in',tag)
    qbad=[];cnt=0
    for g,h in product(G,G):
        def v(i,j):return x[k[state('J',0,0,i,j,g,h)]]
        p=v(0,0);s=sum(v(a,0)for a in range(1,4));o=sum(v(a,b)for a,b in product(range(1,4),repeat=2))
        if p*o<s*s:qbad.append((F(p*o-s*s,n*n),g,h,p,s,o))
    print('Unimposed binary conditional minors',len(qbad))
    if qbad:
        det,g,h,p,s,o=min(qbad)
        print('Worst determinant',float(det),'g,h',g,h,'p,S,O',p/n,s/n,o/n)
    counts=Counter()
    for j,(_,_,entries) in enumerate(bridge.lines(sparse/'position.jsonl.gz'),39934):
        for label,item,a,b in entries:
            if label=='4side':
                letter,g,u,d=item
                counts[letter,u,d]+=F(a,b)*x[j]
    E=list(product(product(range(2),repeat=3),range(2)))
    for c,a,b,u,v in product(range(4),range(4),range(4),E,E):
        j=k[state('U',0,c,a,b,u,v)]
        A=int(a>0);B=int(b>0)
        t=bridge.w.letter(c,A,B)[0]
        if c==0 and A+B==1 and max(a,b)==3:t=6
        counts[(c,A,B,t),*u]-=4*x[j]
    ab,idx=max((abs(a),q) for q,a in counts.items())
    print('Additional U projection. Raw cells',len(counts),'nonzero',sum(bool(a)for a in counts.values()))
    print('Largest discrepancy on per-wing scale',float(ab/(4*n)),idx,'difference',counts[idx]/(4*n))
    assert len(counts)==288 and ((ab==0) if linked else (ab>0))
if __name__=='__main__':
    d,B=assemble();x=unpack(cert/'channel-point.json.gz')
    extra_tests(d[0],x,dot(d[4],x))
