"""Numerical search only. The checker uses rational rows."""
from extend import *
import json,sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from repair2 import project as patch
from time import monotonic
def solve(data,cap=0,margin=0,selection=None,verbose=False,scale=1,method='highs-ipm'):
    keys,eq,ub,cost,total,names=data
    n=len(keys);t=monotonic()
    def matrix(rows):
        a,b,c=[],[],[]
        for i,d in enumerate(rows):
            m=max(map(abs,d.values()))
            for j,w in d.items():a.append(i);b.append(j);c.append(w/m)
        return coo_matrix((c,(a,b)),shape=(len(rows),n)).tocsr()
    A=matrix(eq+[total]);U=matrix(ub)
    b=np.r_[np.zeros(len(eq)),scale/max(total.values())]
    obj=np.zeros(n)
    obj[keys['y',]]=1 if not cap else 0
    bounds=[(scale*margin,None)]*n
    if cap:bounds[keys['y',]]=(0,scale*cap);obj[keys['y',]]=1
    print('solve',n,len(eq),len(ub),scale,margin,cap,flush=True)
    indexes=np.array([i in selection or nm not in ('across','legPSD','product','priorPSD','jointPSD','nearChannel','occupied') for i,nm in enumerate(names)]) if selection is not None else np.ones(len(ub),bool)
    for rnd in range(20):
        res=linprog(obj,A_eq=A,b_eq=b,A_ub=-U[indexes],b_ub=np.full(indexes.sum(),-margin*scale),bounds=bounds,method=method,options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9,'disp':verbose,'time_limit':80.,**({'run_crossover':'off','ipm_optimality_tolerance':1e-8} if margin else {})})
        if not res.success: print('failed',res.message,flush=True);return
        x=res.x/scale
        print('iters',res.nit,'seconds',monotonic()-t,'y',x[keys['y',]],'active',Counter(names[i] for i,u in zip(np.where(indexes)[0],res.ineqlin.marginals) if u<-1.e-8),flush=True)
        bad=(U@x<.25*margin-1e-11)&~indexes
        if not np.any(bad) or margin==0:break
        print('missing',bad.sum(),flush=True);indexes|=bad
    coeff=np.zeros(len(ub))
    coeff[indexes]=-res.ineqlin.marginals
    return x,res.eqlin.marginals,coeff
def dual(data,res):
    keys,eq,ub,cost,total,names=data
    x,a,coeff=res
    D=10**260
    weights={}
    for i,(r,w) in enumerate(zip(eq+ub,np.r_[a[:-1],coeff])):
        v=round(F(D)*F(float(w))/max(map(abs,r.values())))
        if v and (i<len(eq) or v>0):weights[i]=v
    return [D,round(F(D)*F(float(a[-1]))/max(total.values())),weights]
def primal(data,x):
    keys,eq,ub,cost,total,names=data
    y=patch(eq,x)
    dot=lambda r:sum(y[j]*w for j,w in r.items())
    print('min',min(y)/dot(total),'y',y[keys['y',]]/dot(total),'bad',Counter(nm for nm,d in zip(names,ub) if dot(d)<0),flush=True)
    if min(y)<0 or not all(dot(r)==0 for r in eq) or not all(dot(r)>=0 for r in ub):raise ValueError('primal fails')
    return y
if __name__=='__main__':
    f=sys.argv[1]
    path=here.parent/'results'/f
    path.mkdir(exist_ok=True)
    d=run(f)
    if 'p' not in sys.argv:
        res=solve(d,verbose='v' in sys.argv,scale=int(sys.argv[2]))
        if res is None:sys.exit(2)
        (path/'raw.json').write_text(json.dumps(res[0].tolist()))
        (path/'dual.json').write_text(json.dumps(dual(d,res)))
    else:
        selection=None
        res=solve(d,cap=float(sys.argv[3]),margin=float(sys.argv[4]),selection=selection,verbose='v' in sys.argv,scale=int(sys.argv[2]))
        if res is None:sys.exit(2)
        (path/'interior.json').write_text(json.dumps(res[0].tolist()))
        (path/'point.json').write_text(json.dumps(primal(d,res[0])))
