"""All 21 axial matrices using fixed-point intervals and integer square residuals."""
from newbase import *
import numpy as np
def positive(M,E,rho):
 # M/G is entrywise within E/G of the exact matrix. rho is a fixed gap.
 G=10**13; H=10**8; n=len(M)
 assert (M==M.T).all() and M.dtype==np.int64
 # Floating point only proposes an integer matrix, arbitrarily chosen.
 try:L0=np.linalg.cholesky(M/G-np.eye(n)*rho)
 except np.linalg.LinAlgError:return False
 assert np.all(np.abs(L0)<=3)
 L=np.rint(L0*H).astype(np.int64)
 assert max(sum(int(a)**2 for a in row)for row in L)<10**17
 # Thus every absolute partial product sum in L L^t is below 10^17.
 assert np.max(abs(M))<10**14
 R=1000*M-L@L.T
 return all(2*int(row[i])-sum(abs(int(v))for v in row)>1000*n*E for i,row in enumerate(R))
def restore(z):
 G=10**13
 ix,n=proved.baseidx()
 masses=np.array([int(z[4735+j]*G//(z[2889]*int(n[j])))for j in range(1523)]+[0],dtype=np.int64)
 assert min(masses)>=0 and max(masses)<=G
 a=masses[ix].reshape([7]*6)
 weights=[]
 for l,h in proved.alphas():
  y=(G//h)
  assert 0<y<=G/l<=y+2 and G/l<=11*G//10
  weights.append(int(y))
 W=np.array(weights+[0],dtype=object)
 tests=[]
 for j in range(5):
  # rounding error after each of at most four mark steps is <=1.1e + 2*1.5+1
  # from e<=1 at the start. This is less than 26 ticks throughout.
  for k in range(5-j):
   for h in range(1+int(j==2 or j+k==2 or (j,k)==(1,2))):
    if not j:F0=list('IVIV') if h else ['I']*k+['V']*(4-k)
    else:F0=proved.layout((j,k,h))
    assert F0.count('T')==j and F0.count('I')==k
    assert G*2*(2**j)*(7**k)<2**63
    # T has at most two terms per entry. I has seven. V has one.
    M=a
    for i,v in enumerate(F0):
     if v=="T":
      shape=[1]*6;shape[i+2]=7
      M=((M*W.reshape(shape))//G).astype(np.int64)
    for v in F0:M=np.tensordot(M,proved.tensor(v),axes=([2],[0]))
    d=7*3**j
    M=M.transpose(0,2,4,6,8,1,3,5,7,9).reshape(d,d)
    ok=any(positive(M,26*(2**j)*(7**k),v)for v in [3e-5,1e-5,3e-6,1e-6,3e-7,1e-7])
    print('axial',j,k,h,d,ok)
    tests.append(ok)
 assert len(tests)==21
 hits=0
 for j in (1,3,5):
  v,o,a=(F(z[k],u)for k,u in sd18.entries(j))
  l,h=proved.alphas()[j]
  check=o*(l*l*v+o+2*a)>4*a*a
  print('staple',j,check,float(4*a*a/(o*(l*l*v+o+2*a))))
  hits+=int(check)
 print('All axial matrices',sum(tests),'staples',hits)
 return sum(tests),hits
