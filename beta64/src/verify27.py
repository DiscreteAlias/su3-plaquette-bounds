"""Cold verification of the two all-link duals. Does not read optimizer output or caches."""
if not __debug__:raise SystemExit('Enable assertions')
from base26 import reconstruction,prime,price26
from verify24 import price,dec,t,delta,goal,target,changed,read,F
from combo26 import more26
from corners27 import attach,locations,index
from off27 import addoff
from collections import Counter
from itertools import product
from pathlib import Path
import elementary27 as el
import sectors27,local_sign27
def check2(s,name):
    return pair_weights(s,name,read('dual'+name))

def pair_weights(s,name,a):
    e=len(s.eq)
    assert len(a) == e+1+len(s.rows)
    assert min(a[e+1:])>=0 and all(type(i) is int for i in a)
    out=[0]*len(s.k)
    for row,weight in zip(s.eq+[s.onevec]+s.rows,a,strict=True):
        if not weight:continue
        z=max(map(abs,row.values()))
        for j,v in row.items():
            q,r=divmod(weight*v,z)
            out[j]+=q+bool(r)
    bad=[u for i,u in enumerate(out) if i not in (s.one,s.y) and u>0]
    print('Second calculation',name,'positive columns',len(bad),'sum',sum(bad))
    if bad:return None
    assert out[s.y]>0
    v=F(a[e]-out[s.one],out[s.y])
    active=Counter(g.split('.')[0]for g,u in zip(s.tags,a[e+1:],strict=True)if u)
    print('Active four-edge and mixed prices',active['four27'],active['off27'],'total',sum(active.values()))
    return v
