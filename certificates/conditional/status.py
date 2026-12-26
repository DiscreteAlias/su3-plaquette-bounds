"""Matrix coverage and exact diagnostics for the reported floor."""
from certify400 import *
from itertools import combinations
def prior_attack(d,B,mats):
    x=unpack(cert/'further-point.json.gz')
    y=oldpsd(d,B,mats,x,F('1e-9'))
    assert y==F(8040000000000000000,24000000000000000883)
    legacy(d,x)
    xx,yy=tighten(d,x)
    assert F('.334999785119')<yy<F('.334999785120')
    bad=b4=d1=0
    def Det(Q):
        if len(Q)==1:return Q[0][0]
        return sum((1-2*(j%2))*v*Det([r[:j]+r[j+1:]for r in Q[1:]]) for j,v in enumerate(Q[0]))
    for M in signedkeys(d[0]):
        a=[[x[j] for j in t]for t in M]
        p=a[0][0];s=sum(a[0][1:]);o=sum(sum(r[1:])for r in a[1:])
        bad+=p*o<s*s
        d1+=p-2*s+o<0
        b4+=any(Det([[a[i][j] for j in S]for i in S])<0 for k in [2,3,4] for S in combinations(range(4),k))
    print('Old point failures for (1,-1), binary minors and full signed matrices',d1,bad,b4)
    assert (bad,d1,b4)==(50,32,278)
def coverage(d,data,proof,sel):
    k,e,u,c,t,n=d
    assert sel==sorted(set(sel)) and 0<=sel[0] and sel[-1]<len(u)
    used={int(i)-len(e) for i,w in proof[2].items() if int(i)>=len(e) and w}
    assert used<=set(sel)
    T,M,h=data
    index={}
    mult=Counter()
    for mat in M:
        mult[mat[0][0]]+=1
        for s in mat:
            for j in s:
                assert j not in index or index[j]==mat[0][0]
                index[j]=mat[0][0]
    assert len(mult)==119 and sum(mult.values())==400
    for label,rows in [('full model',range(len(u))),('search',sel),('dual',used)]:
        groups=set()
        for i in rows:
            if n[i]=='half400':
                j,={index[y] for y in u[i]}
                groups.add(j)
        if len(u)==69454:
            assert len(groups)==119
            if label=='search':assert {i for i in range(len(u)) if n[i] in ('half400','DCmass','DCsupport','arm','slice','capGain')}<=set(sel)
            if label=='dual':assert sum(n[i]=='half400' for i in rows)==1146
        print(label,'400-matrix coverage:',len(groups),'orbits with directions, representing',sum(mult[j]for j in groups),'ordered pairs.')
    print('Selected',len(sel),'nonzero inequalities',len(used),'weighted equalities',len(proof[2])-len(used))
    print('Charged rows',Counter(n[i] for i in used))
def rebuild(d,B,mats,data,file):
    pack=unpack(file)
    assert len(pack) in (3,4)
    extend400(d,B,mats,data,pack[0])
    if len(pack)==4:deep(d,B,mats,data,pack[1])
    sel,z=pack[-2:]
    coverage(d,data,z,sel)
    return sel,z

