"""Sum of minimum squared demands with two or three fully resolved bins."""
from refined22 import *
from itertools import combinations
def bundles(s):
 for tag,U in [('R',P),('J',G)]:
  bins=defaultdict(list)
  for u in U:bins[u[0]if tag=='J'else 3-sum(u)].append(u)
  for k,l in product(K,repeat=2):
   for leg in [0,1]:
    def out(tag,u,v,i,j):return s.k[key(tag,1,1,i,j,u,v) if leg else key(tag,i,j,1,1,u,v)]
    for i,j in product([1,2],repeat=2):
     if leg and i!=j:continue
     wt=weights(6,i,j)
     labels=sorted(q for q in wt if max(q)>=3)
     assert len(labels)==3 and len(wt)==4
     assert len({(min(a,3),min(b,3))for a,b in wt})==len(wt)
     for length in (2,3):
      for S in combinations(labels,length):
       rhs=[(out('seven',k,l,*label),wt[label]) for label in S]
       entries=[]
       for g,h in product(bins[k],bins[l]):
        p=s.k[key(tag,0,0,i,j,g,h) if leg else key(tag,i,j,0,0,g,h)]
        others=[(out(tag,g,h,min(a,3),min(b,3)),wt[a,b])for a,b in sorted(wt) if (a,b) not in S]
        entries.append((p,others))
       yield (tag,k,l,leg,i,j,S),rhs,entries
def checkbundles(s,z):
 D=10**24;results=[];n=0
 def bounds(j,w):
  return isqrt(w[0]*z[j]*D**2//1),isqrt(w[1]*z[j]*D**2//1)+1
 for code,rhs,entries in bundles(s):
  n+=1;low=high=0;a=0
  for p,others in entries:
   l,u=bounds(p,(9*t[0]**4,9*t[1]**4))
   for j,w in others:
    b,c=bounds(j,w);u-=b;l-=c
   if l>0:a+=1
   low+=max(0,l)**2
   high+=max(0,u)**2
  L=H=0
  for j,w in rhs:
   b,c=bounds(j,w);L+=b;H+=c
  assert L>0 and low<=high
  if low>H*H:results.append((F(low,H*H),code,a,F(H*H,D*D*z[s.one])))
  else:assert high<=L*L
 assert n==768
 print('Bundle conflicts',n,len(results),Counter((code[0],code[3],len(code[6]))for _,code,*_ in results))
 for r,c,a,m in sorted(results,reverse=True)[:4]:print('ratio',float(r),'case',c,'active',a,'needed',float(m*r),'available',float(m))
 return results
