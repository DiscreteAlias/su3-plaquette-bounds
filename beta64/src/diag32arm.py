from fourarm32 import *
from check_path31 import Quick,read
s=Quick(); z=read('witrich31');D=wing.positions(s)
for rec in [[2, K, [160000,0,170000,0,170000,20000,0,0]],[4,55000,[300000,0,0,0,0,0,0,0]]]:
 d=rec[0]
 rr=coeff(D,rec)
 supply=sum(rr[k]*Q(z[k],z[s.one])for k in set(D[1,d+1,a,b][0]for a,b in product(range(16),repeat=2)))
 gap=-sum(v*Q(z[k],z[s.one])for k,v in rr.items())
 print(rec, 'supply',float(supply), 'demand',float(supply+gap), 'ratio',float((supply+gap)/supply))
 assert sum(v*z[k] for k,v in row(D,rec).items())<0
