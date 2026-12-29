from newbase import *
from itertools import combinations
def simple(s,z):
 hits=[]
 for key,m in s.families.items():
  for i,j in combinations(range(7),2):
   a,b,c=z[m[i][i]],z[m[i][j]],z[m[j][j]]
   assert z[m[j][i]]==b
   if a*c<b*b:
    hits.append((F(b*b,a*c),(*key,i,j),tuple(float(F(u,z[s.one]))for u in (a,b,c))))
 print('Two-index failures',len(hits))
 if hits:
  r,k,q=max(hits)
  print('largest',float(r),k,q)
  return len(hits),k,r
