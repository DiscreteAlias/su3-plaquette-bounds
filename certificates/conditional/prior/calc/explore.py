"""Optional numerical discovery using SciPy 1.17. Exact checks are separate."""
from system34 import *
import numpy as np
from scipy.optimize._highspy._core import _Highs as Highs
from scipy.sparse import coo_matrix
import time
import linear
def mat(rows,n):
    a=[];b=[];c=[]
    for d in rows:
        a.append(len(b));r=max(map(abs,d.values()))
        for j,v in d.items():b.append(j);c.append(v/r)
    return a,b,c
def solve(d,cap=None,margin=0.0,scale=1000.,verbose=True,eps=5e-10,timeout=350,lowerobj=None,sub=None,opts={}):
    keys,eq,ub,cost,total,names=d
    if sub is not None:ub=[ub[i] for i in sub]
    h=Highs()
    options={'output_flag':verbose,'solver':'ipm','presolve':'off','run_crossover':'off','time_limit':float(timeout),'ipm_optimality_tolerance':eps,'primal_feasibility_tolerance':1e-8 if cap else 1e-6,'dual_feasibility_tolerance':1e-8 if cap else 1e-6,'threads':1}
    options.update(opts)
    for k,v in options.items():h.setOptionValue(k,v)
    n=len(keys);j=keys['y',]
    obj=np.zeros(n);up=np.full(n,np.inf)
    if cap:up[j]=cap*scale
    else:obj[j]=scale
    lo=np.full(n,margin*scale)
    if lowerobj is not None:lo[lowerobj]=0.
    h.addCols(n,obj,lo,up,0,[],[],[])
    a,b,c=mat(eq+[total]+ub,n)
    q=np.r_[np.zeros(len(eq)),scale/max(total.values())]
    h.addRows(len(a),np.r_[q,np.full(len(ub),scale*margin)],np.r_[q,np.full(len(ub),np.inf)],len(b),a,b,c)
    if options['presolve']=='on':
        h.presolve()
        h2=Highs()
        for k,v in options.items():h2.setOptionValue(k,v)
        h2.setOptionValue('presolve','off')
        h2.passModel(h.getPresolvedLp());h2.run()
        print('sub IPM status',h2.getModelStatus(),h.postsolve(h2.getSolution()))
    else:h.run()
    res=h.getSolution()
    x=np.array(res.col_value)/scale
    print('Solved',h.getModelStatus(),'y',x[j],'min',min(x),flush=True)
    ys=np.array(res.row_dual)/scale
    coeff=ys[len(eq)+1:]
    if sub is not None:
        z=np.zeros(len(d[2]));z[sub]=coeff;coeff=z
    return x,ys[:len(eq)+1],coeff
def dump(p,obj):
    with gzip.open(p,'wt',compresslevel=3) as f:json.dump(obj,f,separators=(',',':'))
def score(B,x,eps=1.e-10,full=False):
    out=[];mins=[]
    for idx,(c,A) in enumerate(entries(B,x)):
        w,U=np.linalg.eigh(A);mins.append(w[0])
        for e,v in zip(w,U.T):
            if e>=-eps:break
            u=np.rint(100000*v/max(abs(v))).astype(int)
            if u@A@u<0:out.append([idx,u.tolist()])
    print('Arms',len(mins),'violated',sum(t<-eps for t in mins),'directions',len(out),'worst',min(mins),flush=True)
    if full:print('by block',list(map(float,mins)))
    return out

def solve_again():
    import argparse
    from verifynew import cert,unpack,tie,extend
    from follow import augment
    from continuation import further
    ap=argparse.ArgumentParser(description="Optional numerical reoptimization. This leaves the reference proofs unchanged.")
    ap.add_argument('--all',action='store_true',help="Use every linear inequality, including zero-weight rows.")
    ap.add_argument('--seconds',type=int,default=350)
    ap.add_argument('--assemble',action='store_true',help="Reconstruct the final problem and check the exact direction signs at the linked point without solving.")
    a=ap.parse_args()
    d,B=assemble();tie(d)
    Z,P,_=unpack(cert/'channel-dual.json.gz')
    mats,_=extend(d,B,Z,P)
    P,m,z=unpack(cert/'linked-dual.json.gz')
    augment(d,P,m)
    if (cert/'further-dual.json.gz').exists():
        W,P,m,z=unpack(cert/'further-dual.json.gz')
        further(d,B,mats,W,P,m)
    selection=unpack(root/'evidence/search-rows.json.gz')
    assert len(selection)==13469 and sorted(set(selection))==selection
    assert 0<=min(selection) and max(selection)<len(d[2])==51113
    assert {int(i)-len(d[1]) for i in z[2] if int(i)>=len(d[1])}<=set(selection)
    if a.assemble:
        pt=unpack(cert/'linked-point.json.gz')
        print(len(d[0]),len(d[1]),len(d[2]),"failed linear tests at linked point",sum(dot(r,pt)<0 for r in d[2]))
        return
    k=len(d[1])
    sub=None if a.all else selection
    result=solve(d,sub=sub,timeout=a.seconds,eps=1e-9,opts={'presolve':'on','small_matrix_value':1.001e-12,'ipm_iteration_limit':120})
    x=result[0]
    candidate=linear.dual(d,result)
    test_dual(d,candidate)
    print("Additional integer four-wing directions suggested at numerical iterate",len(score(B,x)))
    print("These numerical proposals do not modify the saved certificates.")
if __name__=='__main__':solve_again()
