import sys,itertools as it,json
sys.path.insert(0,'joint')
from model import emit
from fractions import Fraction as F
keys,eq,ub,cost,total,names = emit()
def read(f):
 x=json.load(open('joint/'+f+'.json'))
 norm=sum(x[i]*v for i,v in total.items())
 def mass(*w):
  return F(x[keys['cnt',tuple(w.count(j) for j in range(8))]],norm)
 return x,norm,mass
if __name__=='__main__':
 for f in ['positive','prior-positive','repaired']:
  x,norm,mass=read(f)
  p4=mass(0,0,0,0)
  print(f,'p4',float(p4))
  for j in range(1,8):
   p3=mass(0,0,0,j)
   p2=mass(0,0,j,j)
   print(j+1,float(p3),float(p2),float(p3**2/8/p4/p2) if p2 else 'inf',float(p3**2/8/p4-p2), float(p3/4/p4))
