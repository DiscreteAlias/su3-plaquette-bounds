from twocut24 import *
def sub(B,keep):
 name,r,b,n,m,E,X=B
 assert len(set(keep))==len(keep)>0 and all(type(i)is int and 0<=i<r for i in keep)
 return name,len(keep),b,n,m,E,[X[i*r+j] for i,j in product(keep,repeat=2)]
def simultaneous(s,rec):
 L=list(boxes(s))
 assert len(L)==3
 for i,keep,v in rec:
  assert type(i)is int and 0<=i<3
  B=sub(L[i],keep)
  s.ge('both25.'+B[0],grids(B,v))
def first25(s,b,total=None):
 from extend24 import addaxis,addpairs,addfull,jointrows,imposegram,applyshare,impose,imposequota,verify22
 rec=read('pricea25')
 assert [d[2]for d in rec[:3]]==[a for mode,a in read('rulingcross')if mode=='reject']
 assert [(i,l)for i,l,v in rec[:3]]==[(i,list(range(n)))for i,n in enumerate((4,8,20))]
 simultaneous(s,rec)
 print('Simultaneous directions',len(rec),Counter(s.tags[62879:]),flush=True)
 addaxis(s,read('axcosta25'))
 addpairs(s,read('axpaira25'))
 addfull(s,read('twocosta25'))
 jointrows(s,read('costa25'))
 imposegram(s,read('ioga25'))
 applyshare(s,read('csa25'))
 impose(s,read('mula25'))
 imposequota(s,read('quoa25'))
 if total is None:
  from price22 import addround
  addround(s,b,'a25')
 else:verify22.addround(s,b,'a25',total)
