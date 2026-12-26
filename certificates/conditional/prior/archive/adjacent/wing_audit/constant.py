from transverse import *
for f in ['positive','prior-positive','repaired']:
 x,norm,mass=read(f)
 A,B,C = mass(0,0,0,0),mass(0,0,0,6),mass(0,0,6,6)
 cut = 9*A-24*B+128*C
 assert cut < 0
 print(f,'denominator',norm,'A,B,C',*[int(t*norm) for t in (A,B,C)], '9A-24B+128C',cut,float(cut),float(cut/128))
 if f=='positive':
  assert F('-.3257')<cut<F('-.3255')
 for g in [(1,6),(1,2,6,7),(2,7),(3,),(4,),(5,)]:
  B=sum(mass(0,0,0,j) for j in g); C=sum(mass(0,0,j,k) for j,k in it.combinations_with_replacement(g,2))
  print(g,float(B**2/8/A/C))
 print('products',names.count('product'))
 checks={}
 for (tag,*t),j in keys.items():
  if tag!='cnt':continue
  g=t[0]; n=g[0]+g[1]+g[3]+g[6]; u=2*g[0]+g[1]+g[6]; v=2*(g[2]+g[7])+g[4]
  checks.setdefault((n,u,v),0)
  checks[n,u,v]+=x[j]
 vv = sum(F(-3,4)**u*v for (n,u,w),v in checks.items() if n==3)/norm
 print('axial n=3, s=-3/4, r=1',vv,float(vv))
# This separate check is for the witness's uniform seat assignment only.
# It does not add a model-wide cut.
x,norm,mass=read('positive')
A=mass(0,0,0,0); B=mass(0,0,0,3); C=mass(0,0,3,3)
ratio=3*B**2/(8*A*C)
assert ratio>1
print('Uniform binary assignment, class 4 only: A, B, C, ratio',*(float(v) for v in (A,B,C,ratio)))
