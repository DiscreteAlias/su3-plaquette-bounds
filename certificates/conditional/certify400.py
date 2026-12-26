"""Replay the certificate without a solver. Assertions are required."""
from deeper import *
from continuous import continuous
sys.path.insert(0,str(home/'adversary'/'dual'))
import projections
proofs=home/'evidence'
def budgets(d):
    b=projections.caps(d)
    return b
def addcap(d,tables,data):
    k,e,u,_,_,n=d
    mass=Counter();p=Counter()
    keys=set()
    for z in range(400):
        j=data[0]['J'][z][2]
        p[j]+=1
        i,l=k['DC',0,j],k['DC',1,j]
        mass[i]+=1;mass[l]+=1
        keys.add((i,l,j))
    assert len(keys)==119
    assert all(p[v]<=tables['J'][v] for v in p)
    assert [r for r,t in zip(u,n) if t=='DCmass']==[{j:1,i:-1,l:-1} for i,l,j in sorted(keys)]
    tables['DC']=mass
    assert len(set().union(*(set(g)for g in tables.values())))==sum(map(len,tables.values()))
def sharpen(d,proof,tables):
    # The regular checker also enforces every sign and index.
    val=summary(d,proof)
    k,e,u,c,t,n=d
    den,b,w=proof
    r=Counter({k['y',]:-den})
    for j,v in t.items():r[j]+=b*v
    rows=e+u
    for j,m in w.items():
        for i,v in rows[int(j)].items():r[i]+=v*m
    loss=0
    for table in tables.values():
        loss+=max([Q(0)]+[Q(r.pop(j,0),v) for j,v in table.items()])
    loss+=sum((10000 if key[0]=='sl' else 1)*max(0,r[j]) for key,j in k.items())
    best=min(F(1),F(b-loss,den))
    assert val<=best
    print('Budgeted floor y, u, fraction of target increase, residual debit',
        *[exact_digits(a,17)for a in (best,T_LO+GAP_LO*best/6,best/(72*T_HI**6),loss/den)])
    return best
def legacy(d,x):
    N=dot(d[4],x)
    p,S,O,fc,q,G=[F(dot(r,x),N)for r in linkrows.masses(lambda *t:d[0][sq(*t)])]
    D=F(x[d[0]['old','z']],N)
    a=(p-D)*(p+S);b=D*(S+O)
    w=18*T_HI**6;rho=GAP_HI/(6*T_LO)
    assert q/4*(p-G/6)>w*(p+rho*D)**2 and fc*p>w*(p+rho*D)**2
    assert D*O>(S-D)**2 and 4*a*b>((p+S)**2-a-b)**2
    print('Old scalar envelopes and unrestricted trial scales passed.')
def tighten(d,x):
    k,e,u,c,t,n=d
    yy=k['y',];N=dot(t,x)
    assert all(yy not in r for r in e+[t])
    dec,idx=min((F(dot(r,x),r[yy]),i) for i,r in enumerate(u) if r.get(yy,0)>0)
    assert dec>=0
    y=[v*dec.denominator for v in x];y[yy]-=dec.numerator
    val=primal(d,y)
    print('Objective-only tightening, limiting inequality',idx,n[idx],val,float(val))
    return y,val

