from stress27 import single,solo,price,locations,index,read,Q,Counter
from corners27 import norm
if not __debug__:raise SystemExit("Enable assertions")
D=10**12
def ints(V):
    assert all(type(k)is int and k>0 for k in V)
    return [Q(k,D)for k in V]
def one(s,pts,raw,rec):
        j,w,g,v,h,diag,F0,bill,wa,wb=rec
        assert type(j)is int and 0<=j<len(pts)
        top=[]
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
        R=Counter()
        for f,m in P.items():R[pos(f)]+=m
        R[pos(w)]-=2*alpha;R[pos(v)]-=2*beta
        return top[0],norm(R)
def attach(s):
    raw=read('witt28');pts=list(locations());out=[];seen=set();n=len(s.rows)
    for rec in read('newpair28'):
        ex,r=one(s,pts,raw,rec);out.append(ex)
        key=tuple(sorted(r.items()))
        assert key not in seen
        seen.add(key)
        assert sum(raw[j]*v for j,v in r.items())<0
        s.ge('fresh28.'+pts[ex[5]][0],r)
    print('Fresh',n,len(s.rows),Counter(s.tags[n:]))
    for low in (0,Q(1,10000)):
        r=max(i for i in out if i[8]>=low)
        print('fresh peak',float(r[0]),'smaller mass',float(r[8]),pts[r[5]],r[1:5],tuple(map(float,r[6:8])))
    assert len(set(i[1:6]for i in out))==len(out)
