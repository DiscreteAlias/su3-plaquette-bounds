"""Vertex Gram matrices evaluated with integer weights and orbit averages."""
from law import *
@lru_cache(None)
def vox(v):
    z=set()
    for h in (bar,tuple(Z)):
        for w in set(it.permutations(v)):
            for s in it.product(B,repeat=3):
                z.add(tuple(h[p[i^t]] for p,t in zip(w,s) for i in B))
    return tuple(sorted(z))
def vertexgrams(keys):
    trees=[(j,vox(c[1]))for c,j in keys.items()if c[0]=='vertex']
    mats={mask:[[Counter()for _ in Z]for _ in Z]for mask in it.combinations_with_replacement((0,1,2),2)}
    for j,p in trees:
        assert 96%len(p)==0
        for a,b,c,d,e,f in p:
            z=[(True,not c,not (c or d)),(True,not e,not (e or f))]
            for m,A in mats.items():
                if all(z[l][k]for l,k in enumerate(m)):A[a][bar[b]][j]+=96//len(p)
    for m,A in mats.items():
        assert all(A[i][j]==A[j][i] for i in Z for j in range(i))
        yield 'siteVertex',m,A
def rows(keys,cuts,row):
    zz=defaultdict(list)
    for p,u in cuts:zz[p].append(u)
    for p,(tag,m,A)in enumerate(vertexgrams(keys)):
        for u in zz.pop(p,[]):
            if len(u)!=len(A)or any(type(x)!=int for x in u):raise ValueError('wrong direction')
            d=Counter()
            for i,a in enumerate(u):
                if a:
                    for j,b in enumerate(u):
                        if b:
                            for col,w in A[i][j].items():d[col]+=a*b*w
            row(d,tag)
    if zz:raise ValueError('vertex index')
def suggest(keys,x):
    import numpy as np
    lst=[]
    for p,(tag,m,A)in enumerate(vertexgrams(keys)):
        a=np.array([[sum(x[j]*w for j,w in d.items())for d in r]for r in A])/96
        e,v=np.linalg.eigh(a)
        print(tag,m,len(e),sum(e<-1.e-9),e[0],flush=True)
        for k,z in zip(e,v.T):
            if k>=-1.e-9:break
            u=np.rint(200*z/max(abs(z))).astype(int)
            if u@a@u>=0:continue
            lst.append(['V',p,u.tolist()])
    return lst
if __name__=='__main__':
    key=prior(False)[0]
    for f in sys.argv[1:]:
        x=json.loads((here.parent/'results'/f/'raw.json').read_text())if f!='old' else priorpt()
        if f=='old':x=[a/x[key['old','one']]for a in x]
        print(f,len(suggest(key,x)))
