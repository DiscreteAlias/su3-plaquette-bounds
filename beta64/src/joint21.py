"""Exact lift to signed histogram pairs and direct checks on all four tables."""
from law21 import *
def extend(s,z,asrat=True):
 # append the disintegrated J realization given the coarse overlap X
 if len(z)==len(s.k):return z
 assert len(s.k)-len(z)==16424
 # The historical order places J between X and R. Preserve all other columns.
 slots=[j for k,j in s.k.items() if k[0]!='J']
 assert len(slots)==len(z) and slots==sorted(slots)
 v=[0]*len(s.k)
 for j,q in zip(slots,z):v[j]=q
 z=v
 a=defaultdict(int)
 for e,c,t0,g in product(H,H,H,G):a[e,c,t0,g[0]]+=z[s.k[near(e,c,t0,g)]]
 def odds(e,c,t0,g):
  d=a[e,c,t0,g[0]]
  if not d:return 0
  b=z[s.k[near(e,c,t0,g)]]
  return F(b,d) if asrat else b/d
 Z=list(z)
 for (tag,*args),j in s.k.items():
  if tag!='J':continue
  assert Z[j]==0
  e,c,u,v,g,h=args[0];t0=min(3,typ(u,v))
  b=z[s.k[key('X',e,c,u,v,g[0],h[0])]]
  Z[j]=b*odds(e,c,t0,g)*odds(c,e,t0,h)
 return Z if asrat else np.array(Z)
def audit(s,z):
 # z has full law, possibly with rational J entries
 assert len(s.k)==len(z)==41924
 assert not any(sum(v*z[j]for j,v in r.items())for r in s.eq)
 for tag,I,U in [('seven',S,K),('R',H,P),('J',H,G),('X',H,K)]:
  p=0
  for e,c,a,b,u,v in product(I,I,I,I,U,U):
   w=z[s.k[key(tag,e,c,a,b,u,v)]]
   assert w>=0
   p+=w
  assert p==z[s.one]
 print('All four projections of the same exterior checked')
