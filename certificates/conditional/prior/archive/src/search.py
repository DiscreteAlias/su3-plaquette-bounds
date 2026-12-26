"""Optional numerical exploration. The exact replay never imports this module.
Use a new output directory, e.g. python3 -B src/search.py trial --additional.
The default proposes a dual for the original finite row set.
"""
from law import *
from cuts import configs,charge
from verify import dual,primal
from mixed import T_LO,GAP_LO
from scipy.optimize._highspy._core import _Highs as Highs
from scipy.sparse import coo_matrix
from eig import separate
import channels,linear,vertex_gram,numpy as np
def matrix(rows,n):
    a,b,c=[],[],[]
    for i,d in enumerate(rows):
        m=max(map(abs,d.values()))
        for j,w in d.items():a.append(i);b.append(j);c.append(w/m)
    return coo_matrix((c,(a,b)),shape=(len(rows),n)).tocsr()
def separate_new(keys,x):
    import math
    x=np.array(x)
    mx=[]
    for p,(tag,A) in enumerate(configs(keys)):
        m=x[np.array(A)]
        if m.sum()<1.e-8:continue
        eig,U=np.linalg.eigh(m)
        for e,v in zip(eig,U.T):
            if e>=-1.e-8:break
            if len(v)>14:
                idx=np.argsort(-np.abs(v));w=v.copy();w[idx[11:]]=0
                if (w@m@w)<.5*e:v=w
                elif len(v)>30:
                    w=v.copy();w[idx[18:]]=0
                    if (w@m@w)<.3*e:v=w
                    else:continue
            u=np.rint(240*v/max(abs(v))).astype(int)
            val=u@m@u/(u@u)
            if val<-1.e-8:mx.append((val,tag,['M',p,u.tolist()]))
    for p,(tag,j,out)in enumerate(charge(keys)):
        s=[math.sqrt(float(b)*max(0,x[i]))for i,b in out]
        L=sum(s)
        gap=(L*L-float(9*channels.T_LO**4)*x[j])
        if gap>=-1.e-8:continue
        w=[max(1,round(5000*a/L)) if L else 1 for a in s]
        mx.append((gap*4,tag,['Q',p,w]))
    mx.sort()
    ct=Counter();out=[]
    for neg,tag,f in mx:
        if ct[tag]>=135:continue
        ct[tag]+=1;out.append(f)
    print('signed candidates',len(mx),'included',ct,'lowest',[(round(a,6),b) for a,b,c in mx[:3]],flush=True)
    return out
def faster(data,scale=1):
    keys,eq,ub,cost,total,names=data
    h=Highs()
    h.setOptionValue('solver','ipm')
    h.setOptionValue('presolve','off')
    h.setOptionValue('run_crossover','off')
    h.setOptionValue('time_limit',360.)
    h.setOptionValue('ipm_optimality_tolerance',2e-10)
    h.setOptionValue('primal_feasibility_tolerance',1e-6)
    h.setOptionValue('dual_feasibility_tolerance',1e-6)
    n=len(keys)
    obj=np.zeros(n);obj[keys["y",]]=scale
    h.addCols(n,obj,np.zeros(n),np.full(n,np.inf),0,[],[],[])
    M=matrix(eq+[total]+ub,n)
    q=np.r_[np.zeros(len(eq)),scale/max(total.values())]
    h.addRows(M.shape[0],np.r_[q,np.zeros(len(ub))],np.r_[q,np.full(len(ub),np.inf)],M.nnz,M.indptr[:-1],M.indices,M.data)
    h.run();res=h.getSolution()
    x=np.array(res.col_value)/scale
    print('price',h.getModelStatus(),x[keys['y',]],min(x),flush=True)
    if x[keys['y',]]<.30:raise ArithmeticError('IPM did not return a solved system')
    ys=np.array(res.row_dual)/scale
    return x,ys[:len(eq)+1],ys[len(eq)+1:]
def find(data,cap=.33,margin=1e-8,scale=1000,verbose=True,mode=0):
    keys,eq,ub,cost,total,names=data
    h=Highs()
    h.setOptionValue('output_flag',verbose)
    h.setOptionValue('presolve','off')
    h.setOptionValue('solver','ipm')
    h.setOptionValue('run_crossover','off')
    h.setOptionValue('time_limit',600.)
    h.setOptionValue('ipm_optimality_tolerance',5e-10)
    h.setOptionValue('primal_feasibility_tolerance',1e-9)
    h.setOptionValue('dual_feasibility_tolerance',1e-9)
    n=len(keys)
    obj=np.zeros(n);obj[keys['y',]]=mode
    up=np.full(n,np.inf);up[keys['y',]]=cap*scale
    h.addCols(n,obj,np.full(n,margin*scale),up,0,[],[],[])
    a=[];b=[];c=[]
    for d in eq+[total]+ub:
        a.append(len(b));r=max(map(abs,d.values()))
        for j,v in d.items():b.append(j);c.append(v/r)
    q=np.r_[np.zeros(len(eq)),scale/max(total.values())]
    h.addRows(len(a),np.r_[q,np.full(len(ub),scale*margin)],np.r_[q,np.full(len(ub),np.inf)],len(b),a,b,c)
    h.run()
    x=np.array(h.getSolution().col_value)/scale
    print(h.getModelStatus(),x[keys['y',]],min(x),flush=True)
    return x

from scipy.sparse.linalg import lsmr
from scipy.sparse import vstack,csr_matrix,eye,diags
def fix(d,x):
    ks,eq,ub,_,tot,names=d
    n=len(ks);A=matrix(eq+[tot],n);U=matrix(ub,n)
    x=np.asarray(x)
    b=np.r_[np.zeros(len(eq)),1/max(tot.values())]
    print('before',min(x),min(U@x),max(abs(A@x-b)),flush=True)
    # Allow relatively larger changes on coordinates with more slack.
    D=diags(np.maximum(1.e-9,np.minimum(x,6.e-8))*1.e9)
    T=A@D
    R=diags(1/np.sqrt(T.multiply(T).sum(axis=1).A.ravel()))
    S=R@T
    for k in range(4):
        y=lsmr(S,R@(b-A@x),atol=1.e-13,btol=1.e-13,maxiter=2200)
        x=x+D@y[0]
        print('LS',k,y[1:4],min(x),min(U@x),max(abs(A@x-b)),flush=True)
        if min(x)>1.e-12 and min(U@x)>1.e-12:
            try:return linear.primal(d,x)
            except ValueError:pass
        x=np.maximum(x,3.e-11)
        if min(U@x)<0:
            for t in range(4):
                r=U@x
                V=U[r<0]
                if V.shape[0]==0:break
                x+=V.T@((1.e-11-r[r<0])/V.multiply(V).sum(axis=1).A.ravel())
    raise ValueError('fix failed')
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('output',type=Path)
    p.add_argument('--additional',action='store_true',help='add cuts violated by the supplied point')
    p.add_argument('--cap',type=float,help='find an interior point with this upper bound instead')
    p.add_argument('--margin',type=float,default=7e-11)
    a=p.parse_args()
    src=here.parent/'results'
    base=prior()
    v=json.loads((src/'directions.json').read_text())
    keys=build('RJ7xVDCU',base,[])[0]
    if a.additional:
        point=json.loads((src/'point.json').read_text())
        n=dot(base[4],point)
        x=np.array([y/n for y in point])
        v+=vertex_gram.suggest(keys,x)
        v+=separate_new(keys,x)
        v+=[['O',p,u]for e,p,u,t in separate(keys,x,cut=1.e-7)]
        v+=[['P',p,u]for p,u in channels.suggest(keys,x)]
    data=build('RJ7xVDCU',base,None,v)
    a.output.mkdir(parents=True,exist_ok=False)
    (a.output/'directions.json').write_text(json.dumps(v))
    if a.cap:
        x=find(data,a.cap,a.margin,1000,True,0)
        point=fix(data,x)
        y=primal(data,point)
        (a.output/'point.json').write_text(json.dumps(point))
        print('Verified upper for chosen LP',float(y))
    else:
        z=linear.dual(data,faster(data))
        lo=dual(data,z)
        (a.output/'dual.json').write_text(json.dumps(z))
        print('Verified floor',float(lo),float(T_LO+GAP_LO*lo/6))
