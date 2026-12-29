"""Check selected two-input prices and single-input controls at a rounded search point.
The point is a diagnostic only. It has no role in either lower certificate.
"""
from base26 import reconstruction
from corners27 import supports,t,lam,L,index,locations,read
from oracle27 import price,outputs
from pair27 import Q,root,prod
import sectors27 as sx
from itertools import product
from functools import cache
from collections import Counter
if not __debug__:raise SystemExit("Enable assertions")
@cache
def single(w,sign,code):
    assert code in (0,1,2,6,7) and w[1]==w[3]
    tr=lambda x:x if sign==1 else sx.bar[x]
    side=code//5*2
    B,b,a=list(supports(tr(w[side])))[code%5]
    coef={};M={}
    for f in outputs(w,sign):
        h=b+int(tr(f[side])==B)
        if not h:continue
        def cost(k):
            m=3*t[1-k]**2 if code==0 else a
            return (t[k]*h/m)**2*prod(lam(L[i])[k]/lam(L[j])[1-k]for i,j in zip(w,f))
        coef[f]=root(cost(1),True)
        low=cost(0)
        for eta in product(*(sx.choices(w[i-1],w[i])for i in range(4))):
            q=sx.contract(sign,w,f,eta)[2]
            if q:M[eta,f]=low*q
    return coef,M
def solo(p,w,M,split):
    eta=sorted(set(i for i,f in M))
    assert len(eta)==len(split) and all(type(a)is int and a>=0 for a in split) and sum(split)>0
    r=sum(root(p(f)*sum(a*M.get((i,f),0) for i,a in zip(eta,split))/sum(split)) for f in set(f for i,f in M))
    return r*r/p(w)
def test(s):
    def ints(a):
        assert all(type(i)is int and i>0 for i in a)
        return [Q(i,10**12)for i in a]
    raw=read('sample27')
    assert len(raw)==len(s.k) and min(raw)>=0
    pts=list(locations());top=[];classes=set()
    print('UNVERIFIED search sample, normalized y',float(Q(raw[s.y],raw[s.one])))
    for j,w,g,v,h,diag,F0,bill,wa,wb in read('pairplan27'):
        q=pts[j];w=tuple(w);v=tuple(v);F0=list(map(tuple,F0))
        assert v==tuple((i-1)%3 for i in w)
        c,X=single(w,1,g);d,Y=single(v,-1,h)
        assert F0==sorted(set(c)|set(d)) and not {w,v}.intersection(F0)
        def pos(f):return index(s,q,f)
        def p(f):return Q(raw[pos(f)],raw[s.one])
        # Each exact output maps to a different ordered coarse word before taking symmetry orbits.
        assert len({tuple(min(q[3],i)for i in f)for f in F0+[w,v]})==len(F0)+2
        u,z,alpha,beta=ints(diag)
        bump=Q(10000001,10000000)
        payments={f:B*bump for f,B in zip(F0,ints(bill),strict=True)}
        P={w:u*bump,v:z*bump,**payments}
        C={(w,f):alpha*a for f,a in c.items()}
        C.update({(v,f):beta*a for f,a in d.items()})
        ok,n,m=price(P,C)
        assert ok and n==324,(j,w,v,'invalid joint price')
        left=(2*alpha-P[w])*p(w)+(2*beta-P[v])*p(v)
        right=sum(a*p(f)for f,a in payments.items())
        assert left>right>0 and 2*alpha>P[w] and 2*beta>P[v]
        a=solo(p,w,X,wa);b=solo(p,v,Y,wb)
        assert a>1 and b>1,(j,a,b)
        top.append((left/right,w,g,v,h,j,a,b,min(p(w),p(v))))
        classes.add((w,g,v,h,j))
    assert len(top)==len(classes)==92
    print('Locally certified exclusions grouped by exterior table',Counter(pts[r[5]][0]for r in top))
    for limit in (0,Q(1,10000)):
        r=max(t for t in top if t[8]>=limit)
        print('Peak',float(r[0]),r[1:6],pts[r[5]],'solo squared',*[float(x) for x in r[6:8]],'smaller input',float(r[8]))
    V=[(0,2,0,2),(2,1,2,1)];O=outputs(V[1],-1)
    m=[[Q(s)for s in row.split()]for row in ['6.11 11.25 29.5','3.5 38.5 31500','42.25 340 5550']]
    def old(kt):
        f=lambda i:raw[index(s,kt,i)]
        return (f(V[0])+Q('47.8')*f(V[1]))/sum(f(i)*m[i.count(4)][i.count(5)]for i in O)
    print('Previous example, peak on this sample',float(max(map(old,pts))),'at counts 3,3',float(old(pts[15])))
    print('STRESS TEST PASS')
