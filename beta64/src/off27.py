"""An arbitrary nonnegative direction in the two interior leg inputs."""
from corners27 import *
from itertools import combinations_with_replacement
S=10**8
def multirow(s,kt,e,c,code,x,plan):
 assert type(e)is int and e in range(3) and type(c)is int and c in range(3) and code in [0,1,2,6,7]
 assert len(x)==3 and all(type(v)is int and v>=0 for v in x) and max(x)>0
 ids=[i for i,u in enumerate(x) if u]
 assert len(plan)==len(ids)*(len(ids)+1)//2
 R=Counter()
 for (i,j),(h,price)in zip(combinations_with_replacement(ids,2),plan):
  assert type(h)is int and h>0
  w=(e,i,c,j);W,M=info(w,code)
  assert len(price)==len(W) and all(type(v)is int and v>0 for v in price)
  H=max(sum(k/z for k,z in zip(row,price))for row in M)
  g=x[i]*x[j]*(1+(i!=j))
  R[index(s,kt,w)]+=g*Q(h-2*S,S)
  for u,v in zip(W,price):R[index(s,kt,u)]+=g*ceil(v*H*S/h,10**13)
 return norm(R)
def addoff(s,plan):
 sites=list(locations());ini=len(s.rows);seen=set()
 for j,e,c,code,x,terms in plan:
  assert type(j)is int and 0<=j<len(sites)
  kt=sites[j];row=multirow(s,kt,e,c,code,x,terms)
  k=tuple(sorted(row.items()))
  if k not in seen:
   seen.add(k);s.ge('off27.'+kt[0]+'.'+str(code%5),row)
 print('mixed legs',ini,len(s.rows),Counter(s.tags[ini:]),flush=True)
