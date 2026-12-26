from model import *
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

def solve(data,verbose=False,eps=0.,active=None):
    keys,eq,ub,cost,total,names=data
    n=len(keys)
    def mat(rows,sign):
        a,b,c=[],[],[]
        for i,row in enumerate(rows):
            mx=max(abs(x) for x in row.values())
            for j,d in row.items():a.append(i);b.append(j);c.append(float(sign*d/mx))
        return coo_matrix((c,(a,b)),shape=(len(rows),n)).tocsr()
    a=mat(eq+[total],1)
    b=mat(ub,-1)
    v=np.array([cost.get(i,0)/1e4 for i in range(n)])
    picks=np.array([active is None or i in active or nm!='legPSD' for i,nm in enumerate(names)])
    for rnd in range(30):
        res=linprog(v,A_eq=a,b_eq=np.r_[np.zeros(len(eq)),1/max(total.values())],A_ub=b[picks],b_ub=-eps*np.ones(picks.sum()),bounds=(eps,None),method=('highs-ipm' if eps else 'highs'),options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
        if not res.success or active is None:break
        missing=((b@res.x)>-eps*.75)&(~picks)
        print(rnd,"selected",picks.sum(),"adding",missing.sum(),"value",res.fun,flush=True)
        if not np.any(missing):break
        picks|=missing
    if not res.success:print(res.message);return
    print('n,eq,ub,y',n,len(eq),len(ub),res.fun,'active',Counter(h for h,p in zip(np.array(names)[picks],res.ineqlin.marginals) if p<-1.e-8),flush=True)
    if verbose:
        print('e marg.',[sum(ww*res.x[j] for key,j in keys.items() if len(key)==5 and key[0]==e for ww in [total[j]]) for e in [0,1,3,5,6]])
        print('p=',sum(res.x[j] for key,j in keys.items() if key[:4]==(0,0,0,0)))
    return res
if __name__=='__main__':
    for s in [7]:solve(emit(s))
