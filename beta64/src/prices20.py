"""Measured output prices for simultaneous allocations. Discovery in float, proof in integers."""
from common20 import *
def assemble(s):
 n0=0
 rev={v:k for k,v in s.k.items()}
 for g,(src,outputs,h) in enumerate(s.groups):
  a=s.cones[n0:n0+len(src)];n0+=len(src)
  keys=sorted(set(rev[q][4:]for p,rows in a for q,_ in rows))
  ix={k:i for i,k in enumerate(keys)}
  idx=[p for p,_ in a]
  cols=[outputs[k]for k in keys]
  W=[{}for _ in idx]
  for i,(p,m) in enumerate(a):
   assert src[i][1]==p
   for q,b in m:
    label,k,i1,j1,*pair=rev[q]
    assert label=='used' and k==g and (i1,j1)==src[i][0]
    W[i][ix[tuple(pair)]]=q,b
  yield idx,cols,W
 assert n0==438
def support(s,groups,rec):
 g,c=rec
 src,dst,W=groups[g]
 assert len(c)==len(dst) and all(type(x)==int and x>0 for x in c)
 row=Counter()
 for v,j in zip(c,dst):row[j]+=v
 for p,b in zip(src,W):
  row[p]-=floor(9*t[0]**4/sum(w/c[j]for j,(k,w)in b.items()))
 return norm(row)
