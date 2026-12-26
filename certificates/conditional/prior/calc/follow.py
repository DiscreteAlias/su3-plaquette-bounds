"""Last targeted test, retaining the full preceding relaxation."""
from verifynew import *
from law import G
from itertools import product
def linkU(d):
    sys.path.insert(0,str(root/'fresh'/'blocks'))
    import extras
    orig={key:j for key,j in d[0].items() if j<39934}
    pos=list(bridge.lines(sparse/'position.jsonl.gz'))
    UU=extras.u_equations(orig,pos)
    assert len(UU)==120
    d[1].extend(dict(r)for r in UU)
def minors(d,pars):
    k=d[0]
    for idx,l in pars:
        assert type(idx)==int and 0<=idx<400 and type(l)==int
        g,h=G[idx//20],G[idx%20]
        def v(a,b):return k[state('J',0,0,a,b,g,h)]
        q=Counter({v(0,0):l*l})
        for a in range(1,4):
            q[v(a,0)]-=2*l*1000
            for b in range(1,4):q[v(a,b)]+=1000000
        row(d,q,'fixedMinor')
def augment(d,P,m):
    linkU(d)
    channel_rows(d,P)
    minors(d,m)
