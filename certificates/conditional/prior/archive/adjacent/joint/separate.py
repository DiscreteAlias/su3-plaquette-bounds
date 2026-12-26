"""Choose additional rational directions for the leg quadratic forms."""
from build import *
def directions(keys,x):
    for e,c,k in it.product(Z,Z,range(4)):
        if (e,c)>(bar[e],bar[c]):continue
        gram=np.array([[x[keys[(*flips(e,c,a,b),k)]] for a in Z] for b in Z])
        eig,vec=np.linalg.eigh(gram)
        for l,v in zip(eig,vec.T):
            if l>=-1e-7:continue
            v=np.rint(v*100).astype(int)
            yield ' '.join(map(str,(e,c,k,*v.tolist())))
if __name__=='__main__':
    import sys
    for i in range(int(sys.argv[1])):
        data=emit()
        x=json.loads((here/'raw.json').read_text())
        ds=list(directions(data[0],x))
        if not ds:break
        print('direction count',len(ds),flush=True)
        with (here/'forms.txt').open('a') as out:print(*ds,sep='\n',file=out)
        make_dual(emit())
