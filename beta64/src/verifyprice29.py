"""Integer proof of a seven-link matrix inequality. No spectral solver or floating tests."""
from signed29 import *
def exact_psd(B):
    n=len(B);prev=1
    for i in range(n):
        d=B[i][i]
        if d<0:return False
        if not d:
            if any(B[i][i:]):return False
            continue
        for j in range(i+1,n):
            for k in range(j,n):
                h,r=divmod(B[j][k]*d-B[i][j]*B[i][k],prev)
                assert not r
                B[j][k]=h
        prev=d
    return True
def checked_block(z,x):
    c=z.cut
    def val(d):
        a=K*sum(v*x[j] for j,v in d.items())
        assert a==int(a)
        return int(a)
    D=[val(d)for d in z.diag];H=[[0]*c for _ in D]
    for i,j,k,l,r in z.off:
        assert i!=j and j<c and 0<=x[k] and l<=r
        u=l*x[k];w=(r-l)*x[k]
        H[i][j]+=u
        if i<c:H[j][i]+=u
        D[i]-=w;D[j]-=w
    if min(D)<0:return False
    for i in range(c):H[i][i]+=D[i]
    for i in range(c,len(D)):
        if not any(H[i]):continue
        if not D[i]:return False
        nz=[k for k in range(c)if H[i][k]]
        for j in nz:
            for k in nz:
                q,r=divmod(H[i][j]*H[i][k],D[i])
                H[j][k]-=q
                if r:H[j][j]-=1
    return exact_psd(H[:c])
def check(m,x):
    assert len(x)==len(m.labels)and all(type(q)is int for q in x)
    assert all(x[i]>=0 for i in m.nonneg)
    assert all(sum(x[j]*v for j,v in d.items())>=0 for d in m.lin)
    for i,(_,_,z) in enumerate(m.blocks):assert checked_block(z,x),(m.kind,i)
    return Counter(k[0] for k,v in zip(m.labels,x)if v)
def price(s,m,k,x):
    occ=check(m,x)
    V=m.budget(s,k);R=Counter()
    assert len(m.labels)==len(x)
    for j,a in enumerate(x):
        if a:
            for i,v in V[j].items():R[i]+=a*v
    return norm(R),occ
def append(s,plan):
    for kind,group in plan:
        m=Model(kind).build()
        for k,x in group:
            r,occ=price(s,m,k,x)
            print('PSD certified',kind,k,len(m.blocks),len(r),occ,flush=True)
            s.ge('signed29.'+str(kind)+'.'+str(k),r)
