"""Replay. Each lower or exclusion assertion uses integer or rational arithmetic."""
import sys
if not __debug__:raise SystemExit('Assertions must be enabled')
from late19 import *
import upper19 as up
def prove(s,tag):
 assert len(s.k)==len(s.limits) and len(s.tags)==len(s.rows)
 assert all(type(i)==int and type(c)==int and 0<=i<len(s.k) for d in s.eq+s.rows for i,c in d.items())
 return ray.lower(s,read('dual'+tag),tag)
def sharper(s,z):
 # Check the original unrounded allocation coefficients, in the harder direction.
 from math import isqrt
 rev={v:k for k,v in s.k.items()}
 D=10**28
 def terms(i):
  for b in step(L[i],False):
   yield b,F(dim(*b),3*dim(*L[i]))*lam(L[i])[0]/lam(b)[1]
 count=0
 for p,vals in s.cones:
  r=0
  for k,w in vals:
   label,g,i,j,a,b=rev[k];assert label=='used'
   h=s.groups[g][2]
   low=sum(y*t0 for v,y in terms(i) for u,t0 in terms(j) if (coarse(v,h),coarse(u,h))==(a,b))
   assert 0<low<=w
   r+=isqrt((low.numerator*z[k]*D**2)//low.denominator)
  if r*r>=9*t[1]**4*z[p]*D**2:count+=1
 print('True-weight sufficient tests',count)
 assert count==438
def point(s,tag,file,alltests=False):
 z=read(file);v=up.lincheck(s,z,tag)
 if not hasattr(s,'fine'):return v
 for r in (0,1):
  def m(i,j):return sum(z[q]*c for q,c in s.fine[r][i,j].items())
  assert sum(m(i,j) for i,j in product(range(16),repeat=2))==z[s.one]
  for i,j in product(range(15),repeat=2):
   assert m(i,j)<=m(0,0)*D[i]*D[j]*A[i][0]*A[j][0]
  for i,j in product(range(7),repeat=2):
   a=sum(z[q]*c for q,c in s.P[r,i,j].items())
   assert a==sum(m(u,v)for u in bins[i]for v in bins[j])
 v1=up.full(s,z)
 if alltests:
  assert not any(up.conecheck(s,z))
  sharper(s,z)
 return v1
def check():
 print('Casimir block margins',star19.validate())
 assert t[0]>F('.44783821884081') and t[1]<F('.44783821884082')
 assert F('.58084388215303')<target[0]<=target[1]<F('.58084388215304')
 assert F('.52776954201451')<goal[0]<=goal[1]<F('.52776954201453')
 dat=read('data8')
 a=control()
 assert prove(a,'plane')[1]>F('.49784404540933')
 none(a,dat)
 yc,uc=prove(a,'c8')
 assert yc>F('.36963249')
 upc=point(a,'control','witnessc8')
 assert upc<F('.369633482965')
 b=rebuild(dat)
 y,u=prove(b,'b8')
 assert y>F('.369635442218') and u>F('.49870464077656')
 print('Matched improvement guaranteed',float(y-upc),float((y-upc)*delta[0]))
 assert (y-upc)*delta[0]>F('.0000002696')
 assert point(b,'pair','witnessh0')<F('.370249966510')
 assert point(b,'full-input','witnessmix',True)<F('.393998862620')
 n=len(b.rows);met.baseline(b,dat)
 # Guard against the discarded cubic trial coefficient using an independent formula.
 for j in range(13):
  g=F(17+j,20)
  w=floor(18*floor(t[0])**6); r=floor(floor(delta[0])/ceil(t[1]))
  v=met.lifts(b)
  p=mix(*[(c,g0)for c,g0 in zip(star19.st.p,v)if c])
  assert b.tags[n+j]=='circulate'
  assert b.rows[n+j]==norm(mix((2,b.marg([1],[1],[1],[1])),(-w*(1-(1-g)**2),p),(-2*w*g*r,v[8])))
 expansion(b,read('late3'))
 yy,uu=prove(b,'fixed')
 assert (len(b.k),len(b.eq),len(b.rows))==(16840,3590,16839)
 assert yy>F('.37029095110425') and uu>F('.49879484693045') and yy/target[1]>F('.63750512')
 print('counts',Counter(b.tags))
 for k in ['witnessh0','witnessmix']:
  z=read(k);bad=Counter(l for d,l in zip(b.rows,b.tags)if sum(w*z[j]for j,w in d.items())<0)
  print(k,'rejected',bad)
  assert bad['circulate']>0
  if k=='witnessmix':assert bad==Counter(FFmark=22,circulate=9)
 assert point(b,'enlarged','upperfixed')<F('.370650')
 if '--early' in sys.argv:return
 assert point(b,'enlarged + all inputs','fixedpoint',True)<F('.38301')
 import broad19,allplane19,audit19
 assert audit19.exact(b,read('upperfixed'),read('negupperfixed'))==(31,7)
 assert audit19.exact(b,read('witnessmix'),read('negwitnessmix'))==(1,1)
 assert audit19.exact(b,read('fixedpoint'),read('negfixedpoint'))==(10,3)
 broad19.plus(b,read('broad'))
 assert (len(b.k),len(b.eq),len(b.rows))==(16840,3590,22235)
 yb,ub=prove(b,'broad')
 assert yb>F('.37157015198230') and ub>F('.49897088083892') and yb/target[1]>F('.6397074384')
 assert point(b,'broad incl all axial','upperbroad')<F('.396998832701')
 assert allplane19.restore(read('upperbroad'))==(21,3)
 import polish19,limits19
 assert point(b,'broad near','sharpbroad')<F('.372999926912')
 assert point(b,'broad axial near','bothbroad')<F('.38259948923')
 assert allplane19.restore(read('bothbroad'))==(21,3)
 z=read('upperbroad')
 h,m,r=limits19.simple(b,z)
 assert h==138 and m==('leg',0,3,2,0,4) and r>F('206.815')
 polish19.last(b,read('last'))
 assert (len(b.k),len(b.eq),len(b.rows))==(16840,3590,22950)
 yl,ul=prove(b,'last')
 assert yl>F('.37172402739004') and ul>F('.49899205600375') and yl/target[1]>F('.63997235')
 assert point(b,'last','witnessendpoint')<F('.396998902060')
 z=read('witnessendpoint')
 assert allplane19.restore(z)==(21,3)
 h,m,r=limits19.simple(b,z)
 assert h==52 and m==('leg',3,3,1,0,5) and r>F('175.680')
 print('final counts',Counter(b.tags))
 print('ALL CHECKS PASS')
