"""Optional discovery of joint Gram and square-root cuts."""
from channels import suggest
from eig import *
from center import find
def load(f,suffix=''):
    p=here/(f+suffix+'.json')
    return json.loads(p.read_text()) if p.exists() else []
def highprec(keys,x,eps=2.e-11):
    directions=[]
    for p,(name,n,m) in enumerate(tests(keys)):
        mat=np.zeros((n,n))
        for (i,j,k),w in m.items():mat[i,j]+=float(w)*x[k]
        mat=(mat+mat.T)*0.5
        if name=='halfStar':
            diag=np.maximum(1.e-12,np.diag(mat)[1:])
            for cap in [.5,1.,2.,4.,10.,25.,80.,1e6]:
                u=np.r_[1.,-np.minimum(cap,mat[0,1:]/diag)]
                if u@mat@u<-eps:
                    directions.append([p,np.rint(1e6*u/np.max(np.abs(u))).astype(int).tolist()])
        for d in [np.ones(n),1/np.sqrt(np.maximum(np.diag(mat),1e-8))]:
            w,U=np.linalg.eigh(mat*d[:,None]*d[None,:])
            for a,v in zip(w,U.T):
                if a>=0:break
                u=v*d
                if u@mat@u<-eps*(u@u):
                    directions.append([p,np.rint(1e6*u/np.max(np.abs(u))).astype(int).tolist()])
    return directions
def update(f,g,pt=False):
    data=run(f)
    path=here.parent/'results'
    x=json.loads((path/f/('interior.json' if pt else 'raw.json')).read_text())
    sep=highprec(data[0],x) if pt else [[p,v]for _,p,v,n in separate(data[0],x,cut=1e-7)]
    cs=suggest(data[0],x,eps=1.e-11)
    print('cuts',len(sep),len(cs),'at',f,flush=True)
    if not sep and not cs:return False
    for suffix,new in [('',sep),('-channels',cs)]:
        (here/(g+suffix+'.json')).write_text(json.dumps(load(f,suffix)+new))
    return True
if __name__=='__main__':
    f,prefix,p,q=sys.argv[1:5]
    pt='center' in sys.argv
    for i in range(int(p),int(q)+1):
        g=prefix+str(i)
        if not update(f,g,pt):break
        d=run(g);path=here.parent/'results'/g;path.mkdir(exist_ok=True)
        if pt:
            x=find(d,.402,2e-9,100,False,0)
            (path/'interior.json').write_text(json.dumps(x.tolist()))
            if min(x)<0:break
        else:
            res=solve(d)
            if res is None:break
            (path/'raw.json').write_text(json.dumps(res[0].tolist()))
            (path/'dual.json').write_text(json.dumps(dual(d,res)))
        f=g
