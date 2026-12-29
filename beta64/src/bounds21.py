from blocks21 import *
def inputs(s,tag,types):
 # transfer comparisons on the exact opposite pair with common parallel spectators
 D=range(6 if tag=='seven' else 3)
 tl,th,r,R,m,M,n,N,eta,w,W,d,D0=star19.data()
 seen=set()
 def ge(label,d):
  k=tuple(sorted(d.items()))
  if k not in seen:seen.add(k);s.ge(tag+'.'+label,d)
 for g,h in product(types,repeat=2):
  dual=lambda x:gbar(x) if tag=='J'else x
  if (g,h)>min((h,g),(dual(g),dual(h)),(dual(h),dual(g))):continue
  if tag=='R'and(g,h)>min((g[::-1],h[::-1]),(h[::-1],g[::-1])):continue
  def v(e,c,a,b):return s.k[key(tag,e,c,a,b,g,h)]
  for i in [1,2]:
   ge('vac',{v(i,i,i,i):1,v(0,0,0,0):-floor(9*t[0]**6)})
   for flip in (False,True):
    def entry(e,c,l):return v(c,e,l,l) if flip else v(e,c,l,l)
    j=3-i
    # high class for fine Y includes both sextets and adjoint (regroup below)
    A=vv(entry(j,i,i));B=vv(entry(0,j,j));p=vv(entry(i,0,0))
    C0=mix(*[(1,vv(entry(r,q,q)))for r in (range(3,7) if tag=='seven' else (3,)) for q in (i,j)])
    for k,b in product((1,3),(0,F(3,2))):
     lower=floor(3*tl**5+k*tl**4*(6*m+8*n)+b*tl**4)
     ge('occ',mix((1,A),(k,C0),(b,B),(-lower,p)))
    z=F(1,3)
    ge('occ',mix((ceil((1+z)/(3*tl**3)),A),(ceil((1+1/z)*(6/m+8/n)/(3600*tl**2)),C0),(-floor((37*tl/30)**2),p)))
  # Source table with vacancy legs. Exact signs fixed by insertion.
  if tag=='seven':
   for i0 in [3,5]:
    ge('vac',{v(i0,i0,i0,i0):1,v(0,0,0,0):-floor(dim(*L[i0])**2*lam(L[i0])[0]**6)})
def prep(s,B,features):
 setup(s,features)
 translation(s)
 impose_blocks(s,B,read('gr0'))
 if 'Y'in features:inputs(s,'seven',K)
 if 'R'in features:inputs(s,'R',P)
 if 'J'in features:inputs(s,'J',G)
 print('base tests',len(s.rows),Counter(s.tags[31465:]))
def active(s,prices,cut=1e-7):
 return [j for j,r in enumerate(s.rows) if j>=len(prices) or prices[j]>cut or (len(r)<=8 and s.tags[j] not in ('alloc2','legmat')) or s.tags[j]in ('capacity','newalloc','reinsert','exactEnergy')]
