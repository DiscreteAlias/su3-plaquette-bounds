"""IPM discovery followed by crossover. Only rational output is used for verification."""
from linear import *
from scipy.optimize._highspy._core import _Highs as Highs
def find(data,cap=.33,margin=1e-8,scale=1000,verbose=True,mode=0):
    keys,eq,ub,cost,total,names=data
    h=Highs()
    h.setOptionValue('output_flag',verbose)
    h.setOptionValue('presolve','on')
    h.setOptionValue('solver','ipm')
    h.setOptionValue('run_crossover','on')
    h.setOptionValue('time_limit',90.)
    h.setOptionValue('ipm_optimality_tolerance',1e-10)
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
if __name__=='__main__':
    f=sys.argv[1]
    path=here.parent/'results'/f
    path.mkdir(exist_ok=True)
    d=run(f)
    x=find(d,float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),True,int(sys.argv[5]))
    (path/'interior.json').write_text(json.dumps(x.tolist()))
    (path/'point.json').write_text(json.dumps(primal(d,x)))
