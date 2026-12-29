"""Compare the sum of minimum demands to a single resolved output budget."""
from mixed22 import *
def contracts(s):
 for tag,U in [('R',P),('J',G)]:
  bins=defaultdict(list)
  for u in U:bins[u[0]if tag=='J'else 3-sum(u)].append(u)
  for k,l in product(K,repeat=2):
   for leg in [0,1]:
    def out(tag,u,v,i,j):return s.k[key(tag,1,1,i,j,u,v) if leg else key(tag,i,j,1,1,u,v)]
    for i,j in product(range(3),repeat=2):
     if leg and i!=j:continue
     wt=weights(6,i,j)
     for label in sorted(wt):
      if max(label)<3:continue
      rhs=out('seven',k,l,*label)
      entries=[]
      assert len({(min(a,3),min(b,3))for a,b in wt})==len(wt)
      for g,h in product(bins[k],bins[l]):
       p=s.k[key(tag,0,0,i,j,g,h) if leg else key(tag,i,j,0,0,g,h)]
       others=[(out(tag,g,h,min(a,3),min(b,3)),wt[a,b])for a,b in sorted(wt) if (a,b)!=label]
       entries.append((p,others))
      yield (tag,k,l,leg,i,j,label),rhs,wt[label],entries
def count(s,z):
 D=10**24;results=[];n=0
 for code,rhs,w,entries in contracts(s):
  n+=1;low=high=0;a=0
  for p,others in entries:
   l=isqrt(9*t[0]**4*z[p]*D**2//1)
   u=isqrt(9*t[1]**4*z[p]*D**2//1)+1
   for j,(v,m)in others:
    u-=isqrt(v*z[j]*D**2//1)
    l-=isqrt(m*z[j]*D**2//1)+1
   if l>0:a+=1
   low+=F(max(0,l)**2,D**2)/w[1]
   high+=F(max(0,u)**2,D**2)/w[0]
  assert z[rhs]>0 and low<=high
  if low>z[rhs]:results.append((low/z[rhs],code,a,F(z[rhs],z[s.one])))
  else:assert high<=z[rhs]
 assert n==704
 print('Resolved output conflicts',n,len(results),Counter((code[0],code[3])for _,code,*_ in results))
 for r,c,a,m in sorted(results,reverse=True)[:2]:print('ratio',float(r),'case',c,'active',a,'needed',float(m*r),'available',float(m))
 return results
def supportquota(grp,items):
 code,rhs,w,entries=grp
 assert len(items)==len(entries)
 row=Counter({rhs:1})
 for bill,(p,others)in zip(items,entries):
  if not bill:
   assert bill==[]
   continue
  assert len(bill)==len(others) and all(type(x)is int and x>0 for x in bill)
  den=w[1]
  for c,(j,a)in zip(bill,others):
   price=F(c,10**10)
   den+=a[1]/price;row[j]+=price
  row[p]-=floor(9*t[0]**4/den,10**12)
 return norm(row)
def imposequota(s,rec):
 gs=list(contracts(s))
 for i,bills in rec:
  assert type(i)is int and 0<=i<704
  s.ge('quota.'+gs[i][0][0],supportquota(gs[i],bills))
