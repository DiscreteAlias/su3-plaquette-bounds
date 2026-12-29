"""Ordered exteriors. Groups 0..479 are marks, 480..959 are matched legs."""
from true21 import *
from turnover21 import diagonal
def groups(s):
 return list(conditional(s))+[(a,gp) for a,u,v,lab,gp in diagonal(s)]
def addprices(s,rec):
 gs=groups(s);assert len(gs)==960
 bags=[g for t1,g in gs]
 for k,c in rec:
  assert type(k)==int and 0<=k<len(gs)
  s.ge(('leg22.' if k>=480 else 'mark22.')+gs[k][0],prices20.support(s,bags,[k,c]))
def exactplans(s,z,plans,skip=0,exclusions=None):
 gs=groups(s);assert len(gs)==960 and len(plans)==len(gs)-skip
 fails=set();num=ncap=ns=0;ratios=[F(0),F(0)]
 D=10**25;T0=10**15
 for k,((tag,(src,dst,W)),u) in enumerate(zip(gs[skip:],plans),skip):
  lo=6 if tag=='seven'else 3
  leg=int(k>=480)
  pairs=[(i,i)for i in range(lo)] if leg else list(product(range(lo),repeat=2))
  labels=sorted({q for a,b in pairs for q in weights(lo,a,b)})
  assert len(src)==len(pairs) and len(labels)==len(dst)
  load=[0]*len(dst);ix=0
  for j,((a,b),p) in enumerate(zip(pairs,src)):
   wt=weights(lo,a,b);m=0
   assert {labels[h] for h in W[j]}==set(wt)
   for h in sorted(W[j]):
    v,w=wt[labels[h]]
    assert 0<v<=w<=W[j][h][1]
    n=u[ix];ix+=1
    assert type(n)is int and n>=0
    load[h]+=n
    m+=isqrt((v.numerator*n*z[dst[h]]*D**2)//(v.denominator*T0))
   num+=1
   req=9*t[1]**4*z[p]*D**2
   if m*m<req:fails.add(k)
   if m:ratios[leg]=max(ratios[leg],req/(m*m))
  assert ix==len(u) and max(load)<=T0
  ns+=ix;ncap+=len(load)
 print('Sources, ordered capacities, slots',num,ncap,ns,'worst ratios',list(map(float,ratios)),'plan failures',len(fails))
 if exclusions is not None:
  rejected=set();gaps=[];bills=[g for label,g in gs]
  for k,c in exclusions:
   assert type(k)is int and skip<=k<960 and k not in rejected
   row=prices20.support(s,bills,(k,c))
   a=sum(z[i]*v for i,v in row.items()if v>0)
   b=-sum(z[i]*v for i,v in row.items()if v<0)
   assert b>a>=0
   rejected.add(k);gaps.append((F(b,a),k))
  print('Impossible',len(rejected),Counter(gs[k][0] for k in rejected),'max',float(max(gaps)[0]),max(gaps)[1])
  assert fails==rejected
 else:assert not fails
 return fails,ratios
