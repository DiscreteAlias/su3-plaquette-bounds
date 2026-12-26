"""Exact census in the seven-class table. All events remain ordered."""
from family import *
from itertools import combinations
def matrices(d):
    k=d[0]
    for i,j,g,h in product(range(7),range(7),range(4),range(4)):
        M=[[k[state('seven',i,j,a,b,g,h)]for b in range(7)] for a in range(7)]
        assert M==list(map(list,zip(*M)))
        yield (i,j,g,h),M
def determinant(A):
    n=len(A)
    if n<=1:return A[0][0] if n else 1
    old=1;sg=1
    for i in range(n-1):
        if not A[i][i]:
            j=next((j for j in range(i+1,n)if A[j][i]),None)
            if j is None:return 0
            A[i],A[j]=A[j],A[i];sg=-sg
        for a in range(i+1,n):
            for b in range(i+1,n):
                w=A[i][i]*A[a][b]-A[a][i]*A[i][b]
                A[a][b],q=divmod(w,old);assert q==0
        old=A[i][i]
    return sg*A[-1][-1]
def census(d,x):
    N=dot(d[4],x)
    fails=[];owners=set();bad=set();small=0;small6=0;best=(0,)
    for idx,M in matrices(d):
        i,j,g,h=idx
        owners.add(M[0][0])
        A=[[x[u] for u in v]for v in M]
        p=A[0][0];S=sum(A[0][1:]);O=sum(sum(v[1:]) for v in A[1:])
        e=p*O-S*S
        if e<0:
            small+=1
            if i<6 and j<6:
                small6+=1
                best=min(best,(e,idx,p,S,O))
        def minor():
            for r in range(1,8):
                for C in combinations(range(7),r):
                    if determinant([[A[a][b] for b in C]for a in C])<0:return r
        fail=minor()
        if fail:fails.append(fail);bad.add(M[0][0])
        assert e>=0 or fail
    assert len(owners)==246
    print('Seven-label matrix failures by first negative order',Counter(fails),'ordered',len(fails),'orbits',len(bad),'binary',small,'first six binary',small6)
    if small6:print('Worst binary determinant',best[1], 'p S O',*[Q(c,N)for c in best[2:]],'det', Q(best[0],N*N))
    return len(fails),len(bad),small,small6
def sevenpd(d,x):
    N=dot(d[4],x);n=0
    for idx,M in matrices(d):
        A=[[x[u] for u in v]for v in M]
        for j in range(7):A[j][j]-=N*Q(1,10**12)
        n+=pd(A)
    assert n==5488
    print('All 784 seven-class matrices pass at shift 1e-12.',n,'positive pivots.')
