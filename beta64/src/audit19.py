"""Find extra violated axial directions. Verify any candidate by integer evaluation."""
from newbase import *
import numpy as np
def scan(s,x):
 ix,n=proved.baseidx()
 X=np.zeros(7**6);m=ix!=1523
 v=x[4735:6258];X[m]=v[ix[m]]/n[ix[m]]
 X=X.reshape([7]*6)
 w=np.array([float(b)for b,c in proved.alphas()]+[1])
 hits=[]
 for j in range(1,5):
  for k in range(5-j):
   for h in range(1+int(j==2 or j+k==2 or (j,k)==(1,2))):
    code=(j,k,h)
    M=X
    for v0 in proved.layout(code):
     f=proved.tensor(v0)
     if v0=='T':f=f/w[:,None,None]
     M=np.tensordot(M,f,axes=([2],[0]))
    d=7*3**j
    M=M.transpose(0,2,4,6,8,1,3,5,7,9).reshape(d,d)
    assert np.max(abs(M-M.T))<1.e-9
    a,U=np.linalg.eigh(M)
    print(code,d,round(float(a[0]),12),sum(a<-1.e-10))
    for b,u in zip(a,U.T):
     if b>=-1.e-10:break
     y=[int(round(f*10000/max(abs(u)))) for f in u]
     z=proved.exactrow(code,y)
     if sum(v*x[l] for l,v in z.items())<0:hits.append([code,y])
 return hits
def exact(s,z,cuts):
 def val(row):return sum(v*z[j]for j,v in row.items())
 p=Counter()
 for code,y in cuts:
  v=val(proved.exactrow(code,y))
  assert v<0
  p[tuple(code)]+=1
 print('Fresh axial failures',len(cuts),len(p),p)
 K,E,R,t0=load()
 print('Excluded by omitted geometric tests',Counter(t for t,r in R if val(r)<0))
 return len(cuts),len(p)
