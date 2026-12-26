"""Additional exact checks on the stronger witness. No numerical libraries."""
from verify import *
from gram import tests
from channels import dim,hi,step,channels
from extend import L,it
from math import isqrt,lcm
from functools import lru_cache
def pivots(A):
    # Bareiss determinants of successive leading principal submatrices.
    prev=1
    while A:
        b=A[0][0]
        if b<=0:return False
        B=[]
        for r in A[1:]:
            vals=[]
            for j,v in enumerate(r[1:],1):
                w,k=divmod(v*b-r[0]*A[0][j],prev)
                ensure(k==0,'Bareiss division')
                vals.append(w)
            B.append(vals)
        prev=b;A=B
    return True
def md(n,M,x):
    unit=lcm(*(w.denominator for w in M.values()))
    A=Counter()
    for (i,j,k),w in M.items():A[i,j]+=int(w*unit)*x[k]
    ensure(all(v==A[j,i] for (i,j),v in A.items()),'asymmetry')
    if n==513:
        ensure(all(i==0 or j==0 or i==j for i,j in A),'arrow')
        if any(A[i,i]<=0 for i in range(1,n)):return False
        # Upper bound each quotient outward at 24 decimal places.
        D=10**24
        return sum(-(-D*A[0,i]**2//A[i,i]) for i in range(1,n)) < D*A[0,0]
    return pivots([[A[i,j]for j in range(n)] for i in range(n)])
def full(data,x,verbose=True):
    ks,eq,ub,cost,total,names=data
    y=primal(data,x)
    cnt=Counter()
    for j,(name,n,M) in enumerate(tests(ks)):
        if not md(n,M,x):print('indefinite',name,j)
        else:cnt[name]+=1
    norm=dot(total,x)
    print('y',float(y),'q, Q',*(float(F(x[ks['old',i]],norm)) for i in ('q','Q')))
    print('Positive definite:',sum(cnt.values()),cnt)
    # Compare the entire square-root inequality for the specified coarse
    # label projections. Bound each actual v from below using reverse ratios.
    @lru_cache(None)
    def low(i,trunc=False):
        r=L[i]
        def lower(j):return F(dim(j),3*dim(r))/hi(j,r)
        return [(min(L.index(j),3 if trunc else 6) if j in L else (3 if trunc else 6),lower(j)) for j in step(r,False)]
    scale=10**30
    num=Counter();failed=Counter()
    for p,(t,j,out) in enumerate(channels(ks,low)):
        b=sum(isqrt(int((scale**2*v*x[i])//1)) for i,v in out)
        if b*b>9*T_HI**4*x[j]*scale**2:num[t]+=1
        else:
            failed[t]+=1
            if verbose:print('channel failure',t,p)
    print('Root tests:',sum(num.values()),num,'failed:',failed)
    ensure(F('.401982896953')<y<F('.401982896954')<72*T_LO**6,'strong point and target')
    ensure(sum(cnt.values())==305,'matrix count')
    ensure(sum(num.values())==422,'root count')
    ensure(not pivots([[1,2],[2,1]]),'indefinite control')
    print('PASS. This one assignment satisfies all specified matrix and root tests.')
if __name__=='__main__':
    f=sys.argv[1]
    path=here.parent/'results'/f
    full(run(f),json.loads((path/'strong.json').read_text()))
