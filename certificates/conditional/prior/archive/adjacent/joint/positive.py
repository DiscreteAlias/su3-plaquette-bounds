"""Verify all 196 conditional 7 by 7 leg matrices without floating point."""
from verify import *
def pivots(A):
    # Bareiss elimination. Successive leading principal determinants must be positive.
    d=1
    while A:
        b=A[0][0]
        ensure(b>0,'nonpositive leading minor')
        B=[]
        for r in A[1:]:
            vals=[]
            for j,v in enumerate(r[1:],1):
                w,k=divmod(v*b-r[0]*A[0][j],d)
                ensure(k==0,'Bareiss division')
                vals.append(w)
            B.append(vals)
        d=b
        A=B
def run_positive(previous=False):
    keys,eq,ub,cost,total,names=emit()
    name='prior-positive.json' if previous else 'positive.json'
    x=json.loads((here/name).read_text())
    if previous:ub=[r for tag,r in zip(names,ub) if tag!='product']
    ensure(len(x)==len(keys) and all(type(z)==int and z>=0 for z in x),'coordinates')
    norm=dot(total,x)
    ensure(norm>0 and all(dot(r,x)==0 for r in eq) and all(dot(r,x)>=0 for r in ub),'linear constraints')
    y=F(x[keys['y',]],norm)
    ensure(y<F('.409721282'),'target')
    print('Stronger feasible y',float(y),'q, Q',*(float(F(x[keys['old',tag]],norm)) for tag in ('q','Q')))
    for tag,indices in [('b0',[0]),('bF',[1,2])]:
        print(tag,float(F(sum(x[keys[(*flips(e,5,0,0),k)]] for e in indices for k in range(4)),norm)))
    num=0
    for e,c,k in it.product(Z,Z,range(4)):
        M=[[x[keys[(*flips(e,c,a,b),k)]] for a in Z] for b in Z]
        ensure(M==list(map(list,zip(*M))),'symmetry')
        pivots(M)
        num+=1
    print('PASS. All',num,'conditioned leg matrices positive definite in the seven-bin model.')
    if previous:
        test=sum(F(x[j],norm)*F(-3,4)**(2*g[0]+g[1]+g[6])
                 for tag,j in keys.items() if tag[0]=='cnt' for g in [tag[1]] if g[0]+g[1]+g[3]+g[6]==3)
        ensure(F('.3109999')<y<F('.3110001') and F('-.010431')<test<F('-.0104309'),'separation')
        print('FAILS the new joint product test as expected, signed value',float(test))
    else:
        ensure(F('.3139999')<y<F('.3140001'),'extended witness')
        from binary import verify_binary
        verify_binary(keys,x,pivots)
if __name__=='__main__':
    run_positive(True)
    run_positive()
