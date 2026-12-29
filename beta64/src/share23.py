"""Share fine output capacities across every low exterior and all remaining Y inputs."""
from bundle22 import *
def splitgroups(s):
 for tag,U in [('R',P),('J',G)]:
  bins=defaultdict(list)
  for u in U:bins[u[0]if tag=='J'else 3-sum(u)].append(u)
  for k,l in product(K,repeat=2):
   for leg in [0,1]:
    def out(t,u,v,i,j):return s.k[key(t,1,1,i,j,u,v) if leg else key(t,i,j,1,1,u,v)]
    def inp(t,u,v,i,j):return s.k[key(t,0,0,i,j,u,v) if leg else key(t,i,j,0,0,u,v)]
    caps=[];source=[];edges=[];ix={}
    def cap(c,j):
     if c not in ix:ix[c]=len(caps);caps.append(j)
     else:assert caps[ix[c]]==j
     return ix[c]
    for i,j in product(range(6),repeat=2):
     if leg and i!=j:continue
     low=max(i,j)<3
     wt=weights(6,i,j)
     for g,h in (product(bins[k],bins[l]) if low else [(k,l)]):
      sid=len(source);source.append(inp(tag if low else 'seven',g,h,i,j))
      for a,b in sorted(wt):
       q=cap(('Y',a,b),out('seven',k,l,a,b))
       A,B=min(3,a),min(3,b)
       r=cap((tag,g,h,A,B),out(tag,g,h,A,B)) if low else -1
       edges.append((sid,q,r,wt[a,b]))
    yield (tag,k,l,leg),source,caps,edges
def combined(grp,price):
 code,src,cap,edges=grp
 assert len(price)==len(cap) and all(type(c)is int and c>=0 for c in price)
 row=Counter();den=[F(0)]*len(src)
 for c,j in zip(price,cap):row[j]+=c
 for i,k,r,w in edges:
  cost=price[k]+(price[r]if r>=0 else 0)
  assert cost>0
  den[i]+=w[1]/cost
 for p,d in zip(src,den):row[p]-=floor(9*t[0]**4/d,10**11)
 return norm(row)
def applyshare(s,bills):
 groups=list(splitgroups(s));assert len(groups)==64
 for i,price in bills:
  assert type(i)is int and 0<=i<64
  s.ge('jointcap.'+groups[i][0][0],combined(groups[i],price))
def checksplit(grp,z,counts):
 code,src,cap,edges=grp
 assert len(counts)==len(edges)
 D=10**24;T=10**18
 used=[0]*len(cap);supply=[0]*len(src)
 for (i,q,r,(w,h)),a in zip(edges,counts):
  assert type(a)is int and a>=0
  n=min(z[cap[q]],z[cap[r]]) if r>=0 else z[cap[q]]
  cost=n*a
  used[q]+=cost
  if r>=0:used[r]+=cost
  supply[i]+=isqrt(w.numerator*cost*D**2//(T*w.denominator))
 assert all(y<=z[j]*T for y,j in zip(used,cap))
 req=9*t[1]**4*D**2
 assert all(y*y>=req*z[j]for y,j in zip(supply,src))
 return max(req*z[j]/y**2 for y,j in zip(supply,src) if y)
def auditshare(s,z,dat):
 L=list(splitgroups(s));assert len(dat)==len(L)==64
 bad=[];won=[];holes=[]
 for i,(g,(mode,rec))in enumerate(zip(L,dat)):
  if mode=='pass':won.append(checksplit(g,z,rec))
  elif mode=='reject':
   row=combined(g,rec)
   cost=sum(c*z[j] for j,c in row.items() if c>0)
   need=-sum(c*z[j] for j,c in row.items() if c<0)
   assert need>cost>0
   bad.append((F(need,cost),i))
  else:assert mode=='?';holes.append(i)
 print('Shared split',len(bad),Counter((L[i][0][0],L[i][0][-1])for y,i in bad),'passing',len(won),'worst',float(max(won,default=0)),'unresolved',holes,flush=True)
 for r,i in sorted(bad,reverse=True)[:3]:print('Shared peak',i,L[i][0],float(r))
 return bad,holes
