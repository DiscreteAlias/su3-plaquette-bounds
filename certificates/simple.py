"""Two-input tests with no cap gain, and an exact audit of the surplus."""
from charge import *
def simple(d,pt,echo=True):
    T=dot(d[4],pt)
    tab=costs('J')
    assert set(tab[1])=={6,7} and set(tab[2])=={4,7}
    R=Q('.09')
    co=[6*T_LO**2*R-R**2*sum(tab[s].values()) for s in [1,2]]
    assert min(co)>Q(1,20)
    order=[4,6,7]
    def calc(z):
        a,b=info(d[0],'J',z)
        p,q=(pt[a[s][0]] for s in [1,2])
        u,v,w=(pt[b[s]]for s in order)
        return (p+q-20*(u+v+w),z,p,q,u,v,w)
    failures=[calc(z)for z in range(400)]
    worst=max(failures)
    hits=sum(r[0]>0 for r in failures)
    if echo:
        print('K values >',*[exact_digits(v,12)for v in co])
        print('uniform hits',hits,'worst g,h',G[worst[1]//20],G[worst[1]%20],worst[1])
        print('p,q,u,v,w normalized',*[exact_digits(Q(v,T),12)for v in worst[2:]])
        print('excess',Q(worst[0],T),float(Q(worst[0],T)))
    return hits,Q(worst[0],T)
def simple_rows(d):
    seen=set()
    for z in range(400):
        a,b=info(d[0],'J',z)
        p,q=(a[s][0] for s in [1,2])
        u,v,w=(b[s]for s in [4,6,7])
        r=Counter()
        for k in [u,v,w]:r[k]+=20
        r[p]-=1;r[q]-=1
        put(d,r,'twoSource',seen)
