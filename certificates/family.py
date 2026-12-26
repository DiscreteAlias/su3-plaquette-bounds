"""Rational matrix indices and additional Gram forms in the existing system."""
import sys
from pathlib import Path
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder/'conditional'))
from status import *
def atlas(keys):
    classes={}
    out=[]
    perm=(0,2,1,3)
    for idx,(i,j,g,h) in enumerate(product(range(4),range(4),G,G)):
        M=tuple(tuple(keys[state('J',i,j,a,b,g,h)]for b in range(4)) for a in range(4))
        assert all(M[a][b]==M[b][a] for a,b in product(range(4),repeat=2))
        k=M[0][0]
        old=classes.setdefault(k,(idx,M))
        if old[1]!=M:assert old[1]==tuple(tuple(M[a][b]for b in perm)for a in perm)
        out.append(M)
    rep=[i for i,M in classes.values()]
    assert len(rep)==1676 and sum(i<400 for i in rep)==119
    assert {v for M in out for row in M for v in row}=={j for s,j in keys.items() if s[0]=='J'}
    return out,rep
def append_ax(d,Ms,V):
    seen=set()
    for i,w in V:
        assert type(i)==int and 0<=i<6400 and len(w)==4 and any(w) and all(type(a)==int for a in w)
        v=Counter()
        for a,b in product(range(4),repeat=2):
            v[Ms[i][a][b]]+=w[a]*w[b]
        put(d,v,'conditional6400',seen)
def extra(d,B,m,data,Ms,batch):
    V,part,gg=batch
    append_ax(d,Ms,V)
    deep(d,B,m,data,[[part,gg]])
def cover(d,Ms,sel,z):
    n=len(d[1])
    active={int(j)-n for j,w in z[2].items()if int(j)>=n and w}
    assert active<=set(sel) and sel==sorted(set(sel)) and min(sel)>=0 and max(sel)<len(d[2])
    index={}
    for M in Ms:
        for row0 in M:
            for j in row0:assert index.setdefault(j,M[0][0])==M[0][0]
    for lbl,subset in [('search',sel),('dual',active)]:
        groups=set();count=0
        for j in subset:
            if d[5][j]=='conditional6400':
                g,={index[c]for c in d[2][j]}
                groups.add(g);count+=1
        print(lbl, 'rows',len(subset),'explicit directions',count,'orbits',len(groups),'ordered blocks',sum(M[0][0]in groups for M in Ms))
        if lbl=='search':assert len(groups)==1676

