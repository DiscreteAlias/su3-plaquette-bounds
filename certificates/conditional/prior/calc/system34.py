"""Exact assembly, integer sparse rows. No optimizer or floating point."""
from pathlib import Path
import sys,json,hashlib,gzip
from fractions import Fraction as F
from math import lcm
from collections import Counter
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'next'),str(root/'archive'/'src')]
import blocks,bridge,linkrows
from common import prior,sq,dot
from law import build,state
from minors import violated
from verify import dual,primal
from mixed import T_LO,T_HI,GAP_LO,GAP_HI
from certify import losses
sparse=root/'next'/'sparse'
def read(f):
    return json.loads((root/'archive'/'results'/(f+'.json')).read_text())
def assemble(check=True):
    src=prior()
    a=build('RJ7xVDCU',src,[])
    dirs=read('directions')+violated(a[0],read('point'))
    d=build('RJ7xVDCU',src,None,dirs)
    keys,eq,ub,cost,total,names=d
    assert (len(keys),len(eq),len(ub))==(39934,11442,44633)
    if check:
        lo=dual(d,read('sweep'))
        assert lo>F('.31551656')
        print('Audited expanded baseline y, u',float(lo),float(T_LO+GAP_LO*lo/6))
    C=range(4)
    from itertools import product
    for c,a,b,g,h in product(C,C,C,bridge.vecs(3),bridge.vecs(3)):
        assert bridge.jkey(0,c,a,b,g,h)==state('J',0,c,a,b,g,h)
    def mu(*t):return keys[sq(*t)]
    rows=list(linkrows.rows(mu))
    assert len(rows)==224
    ub.extend(rows);names.extend(['cube']*224)
    ub.extend(bridge.direct(keys));names.extend(['direct']*2)
    old=len(keys)
    new,E,A=bridge.extension(keys,sparse,'position',lambda w:keys['wing',0,w])
    assert len(E)==1003 and len(A)==344 and len(new)==4422
    for j,name in enumerate(new):keys[name]=old+j
    eq.extend(E);ub.extend(A);names.extend(['Walsh']*len(A))
    B=blocks.build(sparse)
    assert len(B)==34 and len(keys)==44356
    print('System',len(keys),len(eq),len(ub),'blocks',len(B),flush=True)
    return d,B
if __name__=='__main__':assemble()
def append(d,B,dirs):
    for idx,v in dirs:
        assert type(idx)==int and 0<=idx<34 and len(v)==16 and any(v)
        row=blocks.cut(list(B.values())[idx],v)
        d[2].append({39934+j:a for j,a in row});d[5].append('arm')
def entries(B,x):
    for c,M in B.items():
        yield c,[[sum(z*x[39934+j] for j,z in a.items()) for a in r] for r in M]
def pd(A):
    # Fraction-free elimination. Require positive leading minors.
    n=len(A);den=lcm(*(t.denominator for r in A for t in r))
    m=[[int(t*den) for t in r] for r in A]
    assert all(m[i][j]==m[j][i] for i in range(n) for j in range(i))
    last=1
    for p in range(n):
        a=m[p][p]
        assert a>0, ('pivot',p,'nonpositive')
        for i in range(p+1,n):
            for j in range(p+1,n):
                m[i][j],t=divmod(m[i][j]*a-m[i][p]*m[p][j],last)
                assert t==0
        last=a
    return n
def test_point(d,B,point,shift=F(0)):
    y=primal(d,point);n=dot(d[4],point);pivs=0
    for c,A in entries(B,point):
        for i,r in enumerate(A):r[i]-=shift*n
        pivs+=pd(A)
    print('Exact primal y',float(y),'positive pivots',pivs,'after shift',float(shift))
    assert pivs==544
    return y
def test_dual(d,z):
    lo=dual(d,z);bt,t=losses(d,z)
    assert lo==bt-t
    cnt=Counter(d[5][int(i)-len(d[1])]for i,v in z[2].items()if v and int(i)>=len(d[1]))
    print('Exact dual raw,loss',float(bt),float(t),'floor y',float(lo),'u',float(T_LO+GAP_LO*lo/6),'share',float(lo/(72*T_HI**6)),flush=True)
    print('Dual support',len(z[2]),cnt,flush=True)
    return lo
