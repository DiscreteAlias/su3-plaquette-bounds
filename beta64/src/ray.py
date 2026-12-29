from newbase import *
def lower(s,a,tag):
 # All rows scaled by their maximum absolute coefficient.
 G=10**23
 assert len(a)==len(s.eq)+1+len(s.rows)
 r=[0]*len(s.k);r[s.y]=-G
 power=Counter()
 for i,(w,row) in enumerate(zip(a,s.eq+[s.onevec]+s.rows)):
  assert type(w)==int
  if i==len(s.eq):b=w
  if i>len(s.eq):
   assert w>=0
   if w:power[s.tags[i-len(s.eq)-1]]+=1
  if not w:continue
  m=max(map(abs,row.values()))
  for j,v in row.items():r[j]+=-((-v*w)//m)
 charge=sum(cap*max(0,z)for cap,z in zip(s.limits,r))
 y=min(F(1),F(b-charge,G))
 u=t[0]+delta[0]*y if y>=0 else t[0]+delta[1]*y
 print('CERT',tag, 'n',len(s.k),len(s.rows), 'price',float(F(b,G)), 'debit',float(F(charge,G)),'y',float(y),'u',float(u),'share',float(y/target[1]),flush=True)
 print('paid',sum(power.values()),power.most_common(12),flush=True)
 return y,u
