from law21 import *
from collections import Counter
class Block:
 def __init__(self,key,n,A=None,index=None):
  self.key=key;self.n=n;self.A=A
  if index is not None:self.index=np.array(index);return
  self.index=None
  self.r,self.c,self.k,self.w=[np.array(v)for v in zip(*[(i,j,u,float(c))for(i,j,u),c in A.items()])]
 def matrix(self,x):
  if self.index is not None:return x[self.index]
  B=np.zeros((self.n,self.n))
  np.add.at(B,(self.r,self.c),self.w*x[self.k])
  return (B+B.T)*.5
 def row(self,v):
  assert len(v)==self.n and all(type(a)is int and abs(a)<=10**9 for a in v)
  if self.index is None:return norm(gram.combine(self.A,v))
  b=Counter()
  for i,a in enumerate(v):
   if a:
    for j,c in enumerate(v):
     if c:b[int(self.index[i,j])]+=a*c
  return norm(b)
def original(s):
 out=[Block(name,n,A)for name,n,A in gram.tests(s.k)]
 assert len(out)==305
 return out
def additional(s):return [Block(name,len(M),index=M)for name,M in matrices(s)]
def impose_blocks(s,B,L):
 for i,v in L:
  assert type(i)==int and 0<=i<len(B)
  r=B[i].row(v)
  if r:s.ge('rp.'+B[i].key,r)
def translation(s):
 import strength
 seen=set()
 def row(d):
  a=norm(d);t=tuple(sorted(a.items()))
  if t and t not in seen:seen.add(t);s.eq.append(a)
 strength.strengthen(s.k,row,'D')
 print('translation eqs',len(seen))
