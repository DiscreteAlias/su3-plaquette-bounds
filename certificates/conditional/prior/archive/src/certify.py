"""Exact finite verification plus unsampled directions as negative controls."""
from law import *
from cuts import configs,charge
from verify import primal,dual,mustfail
from mixed import T_LO,T_HI,GAP_LO,GAP_HI
def read(n):return json.loads((here.parent/'results'/(n+'.json')).read_text())
def losses(d,z):
    keys,eq,ub,_,tot,_=d
    den,bt,weights=z
    r=Counter({i:a*bt for i,a in tot.items()})
    rows=eq+ub
    for j,w in weights.items():
        for i,c in rows[int(j)].items():r[i]+=w*c
    r[keys['y',]]-=den
    t=max([F(0)]+[F(r[i],a) for i,a in tot.items()])
    t+=sum(max(0,r[i])*(10000 if k[0]=='sl'else 1) for k,i in keys.items()if i not in tot)
    return F(bt,den),F(t,den)
def negative(d,x):
    ks,_,_,_,total,_=d
    n=dot(total,x)
    neg=Counter();best={}
    for p,(tag,A) in enumerate(configs(ks)):
        assert all(A[i][j]==A[j][i]for i in range(len(A))for j in range(i))
        for i in range(len(A)):
            for j in range(i):
                q=x[A[i][j]]**2-x[A[i][i]]*x[A[j][j]]
                if q<=0:continue
                neg[tag]+=1
                if tag not in best or q>best[tag][0]:best[tag]=(q,p,i,j,[A[i][i],A[i][j],A[j][j]])
    labels=list(ks)
    print('Unimposed negative two-by-two minors by generated family',neg)
    for tag,(q,p,i,j,cols)in sorted(best.items()):
        print('One violation',tag,'index',p,'rows',i,j,'columns',cols,'entries',[x[g]/n for g in cols],'det',-q/n**2)
        print('Corresponding table keys',[labels[g] for g in cols])
    print('These are diagnostic failures outside the finite program.')
    ensure(sum(neg.values())>0,'expected a failed minor')
def main():
    v=read('directions')
    a=prior()
    d=build('RJ7xVDCU',a,None,v)
    ks,eq,ub,_,tot,names=d
    ensure((len(a[0]),len(a[1]),len(a[2]))==(7586,2374,31358),'inherited system')
    ensure(len(ks)==39934 and len(eq)==11442,'dimensions')
    print('variables, equalities, inequalities:',len(ks),len(eq),len(ub))
    print('new coordinates',Counter(k[0]for k,j in ks.items()if j>=len(a[0])))
    print('new tests by family',Counter(names[len(a[2]):]))
    print('raw directions',len(v),Counter(s[0]for s in v))
    print('Gram blocks available',Counter(tag for tag,m in configs(ks)))
    print('root comparisons available',Counter(tag for tag,*m in charge(ks)))
    z=read('dual')
    lower=dual(d,z)
    raw,t=losses(d,z)
    ensure(raw-t==lower,'dual cross-check')
    print('nonzero multipliers',len(z[2]),'uncorrected',float(raw),'charged',float(t))
    print('positive weights',Counter(names[int(j)-len(eq)]for j in z[2]if int(j)>=len(eq)))
    print('lower y',float(lower),'u',float(T_LO+GAP_LO*lower/6),'fraction',float(lower/(72*T_HI**6)))
    print('target y',float(72*T_HI**6),'u',float(T_HI+12*T_HI**6*GAP_HI))
    ensure(F('.409721282008')<72*T_LO**6<72*T_HI**6<F('.409721282009'),'target')
    ensure(len(ub)==43620 and len(z[2])==24676 and len(v)==9940,'finite dimensions')
    ensure(lower>F('.31551384') and T_LO+lower*GAP_LO/6>F('.47097943'),'floor')
    ensure(lower>F('.77006')*72*T_HI**6,'coverage')
    ensure(t<F('1.877e-8'),'residual budget')
    if '--floor' in sys.argv:return
    x=read('point')
    upper=primal(d,x)
    n=dot(tot,x)
    print('upper y',upper,'display',float(upper),'LP gap',float(upper-lower))
    print('q and Q',*(x[ks['old',i]]/n for i in ['q','Q']))
    print('minimum coordinate',min(x)/n,'zero slacks',sum(dot(r,x)==0 for r in ub))
    ensure(lower<=upper<F('.31559') and upper-lower<F('.00007616'),'finite primal')
    for tag,I,A in [('X',H,K),('J',H,G),('R',H,P),('seven',Z,K),('U',H,U)]:
        ensure(sum(x[ks[state(tag,*ix)]]for ix in it.product(I,I,I,I,A,A))==n,'joint mass '+tag)
    ensure(primal(a,x[:len(a[0])])==upper,'inherited primal')
    from glue import audit
    audit(ks,x,n)
    negative(d,x)
    mustfail(lambda:dual(d,[z[0],z[1],{**z[2],str(len(eq)):-1}]))
    ensure(dual(d,[z[0],z[1],{}])<=0,'empty dual')
    for tag in ('X','J','R','seven','U'):
        y=list(x)
        y[next(j for k,j in ks.items()if k[0]==tag)]+=1
        mustfail(lambda:primal(d,y))
    print('PASS. All five masses, primal, dual, 7 negative controls.')
if __name__=='__main__':main()
