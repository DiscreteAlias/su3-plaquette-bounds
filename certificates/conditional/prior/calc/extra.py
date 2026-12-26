"""Additional homogeneous rows and cube lifts."""
from system34 import *
from itertools import product,combinations_with_replacement
def row(d,t,name=None):
    a=dict(blocks.primitive(t))
    if not a:return
    if name is not None:d[2].append(a);d[5].append(name)
    else:d[1].append(a)
def add(*terms):
    return linkrows.linear(*terms)
def old(d):
    k=d[0]
    var=lambda t:{k['old',t]:1}
    q,o,a,h,f,z,one=map(var,['q','o','a','h','f','z','one'])
    p=add((1,one),(-4,q),(1,o),(1,a),(2,h),(3,f))
    s=add((4,q),(-2,o),(-2,a),(-3,h),(-4,f))
    return p,s,o,a,h,f,z
def tie(d):
    p,s,o,a,h,f,z=old(d)
    for k in list(map(F,('.25','.5','.625','.67','.7','.72','.736','.75','.77','.8','.875','.92','.97'))):
        row(d,add((1,z),(-k/4,s),(k*k/(8*(1-k)),o)),'fifth')
    for l in (F('.126'),F('.145'),F('.17'),F('.195')):
        for k in (F('.655'),F('.69'),F('.73')):
            for t in (F('.25'),F('.5'),F('.8'),F(1)):
                row(d,add((1-2*t*l,z),(-k/4,s),(t*l*l,p),(k*k/(8*(1-k)*(1-t*(1-k))),o)),'retain')
def tensor(d,higher=True):
    # Cyclic signs using outward face orientations. Each entry is for one ordered configuration.
    C=range(4);pair=list(combinations_with_replacement(C,2))
    def norm(*t):
        z=tuple(sorted(tuple(sorted(x)) for x in t))
        u=tuple(sorted(tuple(sorted((0,2,1,3)[y] for y in x)) for x in t))
        return min(z,u)
    keys=d[0];one=keys['old','one']
    cols=sorted({norm(*t) for t in combinations_with_replacement(pair,3)})
    assert len(cols)==126
    for t in cols:keys['faces',t]=len(keys)
    def cell(*t):
        j=keys['faces',norm(*t)]
        if all(a!=b for a,b in t):return {j:2,one:-1}
        return {j:1}
    # Every potential signed value lies in [-1,1] by PSD and marginalization.
    # Its parameter x=(1+T)/2 lies in [0,1].
    for t in cols:row(d,{one:1,keys['faces',t]:-1},'caps')
    pairs=sorted({norm(a,b) for a,b in combinations_with_replacement(pair,2)})
    assert len(pairs)==34
    mats=[[[cell(a,b,(i,j)) for j in C]for i in C]for a,b in pairs]
    # P on four side faces, H collects the last four old bins.
    def mu(i,j,a,b):
        g=((0,),(1,),(2,),(3,4,5,6))
        return Counter(keys[sq(*w)] for w in product(g[i],g[j],g[a],g[b],range(4)))
    def agg(M,ii=C,jj=C):
        return add(*[(1,M[i][j])for i in ii for j in jj])
    for (a,b),M in zip(pairs,mats):
        row(d,add((1,agg(M)),(-1,mu(*a,*b))))
    M=mats[0];assert pairs[0]==((0,0),(0,0))
    D=agg(M,range(1,4));Dhi=agg(M,[3])
    row(d,add((1,D),(-1,old(d)[6])))
    if higher:
        # Copy old star inequalities and strengthen only their empty circulation term.
        z=keys['old','z']
        for r,t in list(zip(d[2],d[5])):
            if t in ('starMetric','circulation') and r.get(z,0)<0:
                row(d,add((1,r),(F(9436,10000)*r[z],Dhi)),'capGain')
    return pairs,mats
def tcut(d,mats,index,u):
    M=mats[index]
    assert len(u)==4 and all(type(i)==int for i in u)
    row(d,add(*[(x*y,M[i][j]) for i,x in enumerate(u) for j,y in enumerate(u)]),'slice')
def start(d,mats):
    for i,M in enumerate(mats):
        for a in range(4):
            for b in range(a+1,4):
                for x in ([-12,-6,-3,3,6,12] if a==0 else [-4,-1,1,4]):
                    tcut(d,mats,i,[int(l==a)+x*int(l==b) for l in range(4)])
def conditional(d,params):
    # J conditioning, ordered pair of exterior histograms. y=sum D_s.
    from law import G
    assert len(params)==len(G)**2
    rows=Counter(old(d)[6]);keys=d[0];C=(1,2,3)
    for (g,h),(i,j,l) in zip(product(G,G),params):
        k=F(i,1000);t=F(j,1000);u=F(l,1000)
        assert 0<=k<1 and 0<=t and t*(1-k)<1 and 2*t*u<1
        def at(a,b):return keys[state('J',0,0,a,b,g,h)]
        rows[at(0,0)]+=t*u*u/(1-2*t*u)
        for a in C:
            rows[at(a,0)]-=k/(1-2*t*u)
            for b in C:rows[at(a,b)]+=k*k/(4*(1-k)*(1-t*(1-k))*(1-2*t*u))
    row(d,rows,'fixedJ')
