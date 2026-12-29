"""Both meeting geometries, one joint law and exact shared-link fluxes."""
from newbase import *
from itertools import combinations
from star19 import cas
from collections import defaultdict
def fold(i,j,dual=bar):
 return min((i,j),(j,i),(dual[i],dual[j]),(dual[j],dual[i]))
def dot(d,x):return sum(x[j]*float(w)for j,w in d.items())
def sub(a,b):return mix((1,a),(-1,b))
def mul(v,a):return mix((v,a))
@lru_cache(None)
def bounds(i,j,others):
 # Casimir pair in all compatible total channels.
 possible=set(fusion(L[i],L[j]))
 h=others.count(6)
 if h<2:
  out={(0,0)}
  for a in others:
   if a<6:out={y for x in out for y in fusion(x,L[a])}
  if h==1:possible={z for z in possible if any(sum(y)>=3 for x in out for y in fusion(z,x))}
  else:possible&={x[::-1] for x in out}
 vals=[3*(cas(L[i])+cas(L[j])-cas(z)) for z in possible]
 assert vals and all(q.denominator==1 for q in vals)
 return int(min(vals)),int(max(vals))
def flux(s):
 # variables are six times the mixed Casimir, projected to two labels.
 prob,fl=defaultdict(Counter),defaultdict(Counter)
 for g in proved.orbitlists():
  p=s.k['vertex',g]
  nodes=sum(g,())
  cache={};gauss=defaultdict(Counter)
  for a,b in combinations(range(6),2):
   x,y=nodes[a],nodes[b];r=int(a//2==b//2)
   key=(r,*fold(x,y));prob[key][p]+=1
   if not x or not y or max(x,y)>=6:continue
   # equivalent oriented pairs have the same conditional flux
   kind=(r,tuple(sorted(((x,nodes[a^1]),(y,nodes[b^1])))))
   if kind not in cache:
    lo,hi=bounds(x,y,tuple(sorted(nodes[k] for k in range(6)if k not in (a,b))))
    d={p:lo}
    if lo<hi:
     u=s.var(('split',g,kind));d[u]=hi-lo
     s.ge('flux-cap',{p:1,u:-1})
    cache[kind]=d
   for z in (gauss[a],gauss[b],fl[key]):z.update(cache[kind])
  if 6 not in nodes:
   seen=set()
   for a,i in enumerate(nodes):
    if not i:continue
    d=gauss[a];d[p]-=int(6*cas(L[i]))
    h=tuple(sorted(d.items()))
    if h not in seen:s.equal(mul(1,d));seen.add(h)
 # folded marginal = sum of counts/(12 or 3)/orbit size
 pairs={};F6={};base={}
 for r in range(2):
  for i,j in product(range(7),repeat=2):
   a,b=fold(i,j)
   key=r,a,b
   if key not in base:
    n=sum(fold(x,y)==(a,b) for x,y in product(range(7),repeat=2))*(3 if r else 12)
    if r:
     k=s.var(('opposite',a,b));s.equal(mix((1,prob[key]),(-n,vv(k))))
     m=vv(k)
    else:m=s.ang[a,b]
    y={}
    if fl[key]:
     z=s.var(('flux6',r,a,b),120)
     # nonnegative shift, valid by Cauchy
     assert 36>=6*max(cas(u) for u in L[:6])
     s.equal(mix((1,fl[key]),(36*n,m),(-n,vv(z))))
     y=mix((1,vv(z)),(-36,m))
    base[key]=m,y
   pairs[r,i,j],F6[r,i,j]=base[key]
 s.P=pairs;s.F6=F6
 for r in range(2):
  # simple order-two reflection and signs for real and imaginary forces
  for eps in (-1,1):
   i,j=1,2
   # Cauchy of traceless matrix words
   den=alpha(L[1])[0]**2
   def quotient(a,b,scale=10**12):
    return {k:ceil(v/b[0 if v>0 else 1],scale) for k,v in a.items()}
   P=lambda i,j:pairs[r,i,j]
   A=mix((8,P(0,0)),(-1/alpha(L[5])[1],P(5,0)))
   A={k:ceil(v) for k,v in A.items()}
   BB=mix((2*eps/alpha(L[3])[0 if eps>0 else 1],P(3,0)),(-4*eps/alpha(L[1])[1 if eps>0 else 0],P(1,0)))
   BB={k:ceil(v) for k,v in BB.items()}
   # 9*(Z_- - E[chi chibar]/9) = F6_12/alpha^2
   # 9*(Z_+ - E[chi chi]/9) = -F6_11/alpha^2
   flx=mix((1,F6[r,1,2]),(-eps,F6[r,1,1]))
   for sign in (-1,1):
    s.ge('Fierz',mix((1,A),(1,BB),(1,quotient(mul(sign,flx),tuple(x**2 for x in alpha(L[1]))))))
 # RP of complex gradients of single factors divided by original w, opposite legs.
 # <(D chi_i/w)_x, (D chi_j/w)_-x>, diagonalized on conjugate ± directions.
 for i in [1,3,5]:
  for eps in (-1,1):
   s.ge('fluxRP',mix((1,F6[1,i,bar[i]]),(eps,F6[1,i,i])))
