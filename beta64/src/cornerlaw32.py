"""Integer verification of the binary arms and corners jointly, with no PSD assertion."""
import outer32 as o
from itertools import product
from graph19 import read
from math import lcm
from collections import Counter
T=list(product(range(3),repeat=4))
def incident(j):
    r,g=divmod(j,16)
    return [r]+[81+12*i+4*T[r][i]+(g>>i&1)+2*(g>>((i-1)%4)&1)for i in range(4)]
def rhs(s,z,D,f,d):
    B=[0]*129
    for a,b in product(range(16),repeat=2):
        j,c=D[f,d,a,b]
        assert 16*c==int(16*c)and c>0
        e,v=D[f,d,b,a];assert c*z[j]==v*z[e]
        h=tuple((a>>k&1)+(b>>k&1)for k in range(4))
        B[T.index(h)]+=int(16*c)*z[j]
    R=[sum(16*m*z[j] for j,m in r.items())for r in o.far(s,f,d)]
    for i,k,q in product(range(4),range(4),range(4)):
        u=R[16*i+4*k+q]
        if k==1:assert u==R[16*i+8+q]
        B[81+12*i+4*k.bit_count()+q]+=u
    return B
def check(s,z,name='cornerlaw32'):
    D=o.p.patch.positions(s);A=read(name)
    assert len(A)==18
    n=0
    for (f,d),(p,q,den,entries)in zip(product(range(3),o.DSET),A,strict=True):
        assert (p,q)==(f,d)and type(den)is int and den>0
        B=rhs(s,z,D,f,d);a=[0]*129
        for j,v in entries:
            assert type(j)is type(v)is int and 0<=j<1296 and v>0
            for k in incident(j):a[k]+=v
        assert a==[den*b for b in B]
        n+=len(entries)
    print('Exact arm and corner probability extension',len(A),'blocks',n,'positive compressed entries')
    return True
