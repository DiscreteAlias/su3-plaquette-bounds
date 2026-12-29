from push19 import *
from repair2 import project
def fixed(s):
 # Tighten the outward intervals to their lower endpoints on a trial subspace.
 eq=list(s.eq);rows=[];labs=[]
 for r,l in zip(s.rows,s.tags):
  if l=='reinsert' or (l=='exactEnergy' and s.y in r):
   if max(r.values())>0 and (l=='reinsert' and any(j in r and r[j]>0 for k,j in s.k.items() if k[0]=='charge') or l=='exactEnergy' and r[s.y]>0):eq.append(r)
  else:
   if max(r.values())<=0:print('zero row',l,r)
   rows.append(r);labs.append(l)
 return eq,rows,labs
