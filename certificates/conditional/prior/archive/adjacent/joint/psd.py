"""Search for a witness with positive definite leg matrices."""
from build import *
from repair import patch
def seek(data,margin=2e-7):
    keys,eq,ub,cost,total,names=data
    sel=[i for i,name in enumerate(names) if name not in ('legPSD','product','jointPSD','priorPSD')]
    rows=[ub[i] for i in sel]
    ref=float(margin)
    n=len(keys);sc=1000
    def mat(rs,sign=1):
        a,b,c=[],[],[]
        for i,r in enumerate(rs):
            s=max(map(abs,r.values()))
            for j,d in r.items():a.append(i);b.append(j);c.append(float(sign*d/s))
        return coo_matrix((c,(a,b)),shape=(len(rs),n)).tocsr()
    A=mat(eq+[total])
    B=np.r_[np.zeros(len(eq)),1/max(total.values())]
    v=np.zeros(n)
    v[keys['y',]]=0.0
    positions=[np.array([[keys[(*flips(e,c,i,j),k)] for i in Z] for j in Z]) for e,c,k in it.product(Z,Z,range(4)) if (e,c)<=(bar[e],bar[c])]
    for z in positions:
        for i in Z:rows.append({z[i,i]:1})
    rhs=[2e-9]*len(sel)+[ref]*7*len(positions)
    box=[(2e-9*sc,None)]*n
    box[keys['y',]]=(0,.314*sc)
    from binary import allocations
    ops=[]
    for table in allocations(keys):
        a=np.zeros((16,16,n))
        for i,j in it.product(range(16),repeat=2):
            js,w=table[i][j]
            a[i,j,js]=w
        a/=a.max()
        ops.append(a)
    hist=[]
    for rnd in range(100):
        res=linprog(v,A_eq=A,b_eq=B*sc,A_ub=mat(rows,-1),b_ub=-sc*np.array(rhs),bounds=box,method='highs-ipm',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9,'ipm_optimality_tolerance':1e-8,'run_crossover':'off'})
        if not res.success:
            res=linprog(v,A_eq=A,b_eq=B*sc,A_ub=mat(rows,-1),b_ub=-sc*np.array(rhs),bounds=box,method='highs-ds',options={'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
        if not res.success:print(res.message);break
        x=res.x/sc
        hist.append(x)
        for n0 in [min(8,len(hist)),min(3,len(hist)),len(hist)]:
            xx=np.mean(hist[-n0:],axis=0)
            g=np.linalg.eigvalsh(xx[np.array(positions)])[:,0].min()
            g=min([g]+[np.linalg.eigvalsh(a@xx)[0] for a in ops])
            if g>1e-10: 
                x=xx
                print('average wins',n0,g,flush=True)
                ref=g
                break
        low=1;count=0
        for z in positions:
            vals,vectors=np.linalg.eigh(x[z])
            low=min(low,vals[0])
            for l,u in zip(vals,vectors.T):
                if l>=ref*.1:continue
                row=defaultdict(float)
                for i,j in it.product(Z,Z):row[z[i,j]]+=u[i]*u[j]
                rows.append(row)
                rhs.append(ref/max(map(abs,row.values())))
                count+=1
        for a in ops:
            vals,vectors=np.linalg.eigh(a@x)
            low=min(low,vals[0])
            for l,u in zip(vals,vectors.T):
                if l>=ref*.0001:continue
                r=np.einsum('i,j,ijk->k',u,u,a)
                row={j:r[j] for j in np.where(abs(r)>1e-12)[0]}
                rows.append(row)
                rhs.append(ref*.003/max(map(abs,row.values())))
                count+=1
        print(rnd,len(rows),count,low,'y',x[keys['y',]],'min',x.min(),flush=True)
        if count==0:
            y=patch(eq,x)
            def dot(r):return sum(a*y[i] for i,a in r.items())
            if min(y)<=0 or any(dot(r)<0 for r in ub):print('repair failed');return
            print('valid',y[keys[('y',)]]/dot(total))
            (here/'positive.json').write_text(json.dumps(y)+'\n')
            return
if __name__=='__main__':seek(emit())
