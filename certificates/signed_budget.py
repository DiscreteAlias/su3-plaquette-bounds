"""Supplemental replay for the final point. Run standalone or inside the main proof."""
from majorant import *
from sevenforms import sevenpd,matrices
def full(d,B,m,ms,data,point):
    p,y=point('fine5',d,B,m,ms,data)
    sevenpd(d,p)
    stub=[d[0],[],[],None,d[4],[]]
    ev=folder/'evidence'
    price_rows(stub,unpack(ev/'probe.gz'))
    assert len(stub[2])==112 and all(dot(r,p)>0 for r in stub[2])
    print('All 112 probe inequalities pass strictly.')
    certify_complete(d,data,p,unpack(ev/'fine5full.gz'))
    assert y==Q(8320900249275335228634775709,23999999999999989165000000000)
    return y
def use(d,ms,sel,z):
    from collections import defaultdict
    owners=defaultdict(dict)
    n=len(d[1])
    active={int(r)-n for r,v in z[2].items() if int(r)>=n and v}
    assert active<=set(sel)
    for tag,matrices1,allowed in [('J',ms,('conditional6400','half400','JAxial')),('seven',[q for _,q in matrices(d)],('sevenAxial',))]:
        for M in matrices1:
            r=M[0][0]
            for q in M:
                for c in q:assert owners[tag].setdefault(c,r)==r
        for label,rows in [('selected',sel),('positive',active)]:
            keys=set()
            for j in rows:
                if d[5][j]in allowed:
                    ix,={owners[tag][a]for a in d[2][j]}
                    keys.add(ix)
            missing=[i for i,M in enumerate(matrices1) if M[0][0] not in keys]
            print(label,tag,'including inherited rows, orbits',len(keys),'ordered blocks',len(matrices1)-len(missing),'missing',missing[:30])
            if label=='selected':assert not missing
if __name__=='__main__':
    from proof import stages,point
    for level,d,B,m,ms,data,y,sel,z in stages(5,fast=True):pass
    use(d,ms,sel,z)
    print('Strongest model point',full(d,B,m,ms,data,point))
