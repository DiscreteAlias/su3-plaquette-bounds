"""Exact separations and a second independent extension test."""
from law import *
from vertex_gram import vertexgrams
def reject():
    base=prior(False)
    ks,eq,ub,cost,tot,names=base
    A=next(vertexgrams(ks))[2]
    for name in ('strong','point'):
        x=priorpt(name);n=dot(tot,x)
        a=2*abs(x[ks[sq(1,2,0,1,2)]]-x[ks[sq(1,2,0,2,2)]])
        b=sum(x[ks[bridge(1,2,3,2,l)]]for l in K if l!=2)
        print(name,'necessary sign transport: LHS <= RHS',a/n,b/n,'gap',F(a-b,n))
        ensure(a>b,'transport')
        p=[x[ks[bridge(0,0,t,2,2)]] for t in range(5)]
        z=p[0]-3*p[3]+9*(p[1]+p[2]+p[4])
        print('two-count reflection',z/n,F(z,n))
        if name=='strong':ensure(z<0,'axial')
        neg=0
        for i,j,k,l in it.product(H,repeat=4):
            r=[x[ks[bridge(i,j,t,k,l)]]for t in range(5)]
            neg+=int(r[3]**2>4*r[0]*(r[1]+r[2]+r[4]))
        print('indefinite binary conditional instances',neg)
        if name=='strong':ensure(neg==12,'count of indefinite instances')
        v=(0,1,-1,0,0,0,0)
        val=sum(v[i]*v[j]*dot(A[i][j],x)for i,j in it.product(Z,Z))
        print('vertex',v,val/(96*n),F(val,96*n))
        ensure(val<0,'odd fundamental sign')
    tag,w=json.loads((here.parent/'results'/'excludeX0.json').read_text())
    ensure(tag=='X','unexpected model')
    d=build(tag,base,[]);rows=d[1][len(eq):];N=len(ks)
    print('joint equality count',len(rows))
    r=Counter()
    for i,t in w.items():
        ensure(0<=int(i)<len(rows)and type(t)==int,'extension certificate')
        for j,q in rows[int(i)].items():r[j]+=t*q
    ensure(all(z>=0 for j,z in r.items() if j>=N),'negative new coefficient')
    x=priorpt()
    delta=dot({j:z for j,z in r.items() if j<N},x)
    ensure(delta>0,'sign of obstruction')
    print('Second extension certificate with',len(w),'rows. Positive fixed contribution',F(delta,dot(tot,x)),float(F(delta,dot(tot,x))))
if __name__=='__main__':reject()
