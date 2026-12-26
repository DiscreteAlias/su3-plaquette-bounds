"""Suggest rational Gram directions by numerical diagonalization."""
from linear import *
from gram import tests,combine
def separate(keys,x,cut=1e-6):
    cands=[]
    for p,(name,n,m) in enumerate(tests(keys)):
        mat=np.zeros((n,n))
        for (i,j,k),w in m.items():mat[i,j]+=float(w)*x[k]
        if np.max(np.abs(mat-mat.T))>5e-8:raise ValueError(('symmetry',name,p))
        lam,vec=np.linalg.eigh(mat)
        for l,u in zip(lam,vec.T):
            if l>=-cut:break
            v=np.rint(u*120/np.max(np.abs(u))).astype(int).tolist()
            val=sum(x[k]*float(w) for k,w in combine(m,v).items())
            if val<0:cands.append((float(l),p,v,name))
    return sorted(cands)
if __name__=='__main__':
    f=sys.argv[1];g=sys.argv[2];path=here.parent/'results'
    d=run(f)
    x=json.loads((path/f/'raw.json').read_text())
    ds=separate(d[0],x)
    print('cuts',len(ds),Counter(t[-1] for t in ds),'lowest',[(round(t[0],5),t[-1])for t in ds[:7]])
    cfg=here/(g+'.json')
    prev=json.loads((here/(f+'.json')).read_text()) if (here/(f+'.json')).exists() else []
    cfg.write_text(json.dumps(prev+[[p,v]for _,p,v,n in ds[:int(sys.argv[3])]]))
