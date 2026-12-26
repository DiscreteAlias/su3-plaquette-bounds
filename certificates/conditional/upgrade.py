"""Exact rules for signed exterior matrices and split cap gains at six."""
from origin import *
from math import ceil
from fractions import Fraction as Q
from collections import defaultdict
from itertools import product
coef=((Q('.2965'),Q('.5935')),(Q('.3634'),Q('.7063')),(Q(1),Q(1)),(Q(0),Q(1)))
def kernel_tests():
    from mixed import ORDER
    assert ORDER>=54
    for start,C in [(1,3*T_HI*(1+coef[0][0])),(2,3*T_HI*(1+coef[0][1]))]:
        targets=[(d-j,j)for d in range(start,12)for j in range(d+1)]
        val=min(sum(A[J] for J in step(r,sign))/(A[r]+TA) for r in targets for sign in (True,False))
        assert val>C
        for k in range(3):
            a=Q((12-k)*(11-k),(k+1)*(k+2)*(k+3)*(k+4))
            assert a*(k+4-C)>C-k
        print('Directed kernel, degrees starting at',start,'minimum through degree 11',float(val),'required',float(C))
    rho=GAP_LO/(6*T_HI)
    q=min([Q(6)]+[BS[d-i,i]/(A[d-i,i]+TA)for d in range(2,6)for i in range(d+1)])-6*T_HI
    assert rho>coef[1][0] and q/(6*T_HI)>coef[1][1]
    assert Q('1.071198')<6*T_LO**2 and Q('.05121516')<9*T_LO**6
def buildtables(d):
    k=d[0];out={}
    for tag in ('J','seven'):
        sz=4 if tag=='J' else 7
        pairs=list(product(G if tag=='J' else range(4),repeat=2));entries=[]
        for ix,(i,j,p,S,O,t) in enumerate(events(k,tag)):
            g,h=pairs[ix%len(pairs)]
            m=[k[state(tag,i,j,a,0,g,h)] for a in range(1,sz)]
            assert Counter(m)==S
            entries.append((i,j,p,Counter(m[:2]),Counter(m[2:]),O,t))
        out[tag]=entries
    return out
def conjugate(tag,idx):
    if tag=='J':
        group,rem=divmod(idx,400)
        b=[0,2,1]
        g,h=divmod(rem,20)
        return 400*(3*b[group//3]+b[group%3])+20*G.index(hg(G[g]))+G.index(hg(G[h]))
    g,rem=divmod(idx,16)
    b=[0,2,1,4,3,5]
    return 16*(6*b[g//6]+b[g%6])+rem
def put(d,r,name,seen=None):
    z=blocks.primitive(r)
    if not z or (seen is not None and z in seen):return
    if seen is not None:seen.add(z)
    d[2].append(dict(z));d[5].append(name)
def ceiling(r):return {j:ceil(10**10*c) for j,c in r.items() if c}
def at(param,kind):
    a,b=coef[kind]
    assert type(param)==int and 0<=param<1000
    k=Q(param,1000)
    if not a:return 0,k,-k/(4*(1-k))
    R=a*k/(1-k)
    return a*k,b*R/(b+R),-R*R/(4*(a+R))
def lower(info,k,kind):
    i,j,p,f,h,o,t=info
    sf,sh,qo=at(k,kind)
    return add((sf,f),(sh,h),(qo,o))
def capcols(d,mats,tab):
    k=d[0];seen=set()
    hist=defaultdict(lambda:[Counter(),Counter()])
    sums=[Counter(),Counter()]
    for z,(g,h) in enumerate(product(G,G)):
        p=tab['J'][z][2]
        if p not in seen:
            seen.add(p)
            for typ in range(2):k['DC',typ,p]=len(k)
            f,u=k['DC',0,p],k['DC',1,p]
            put(d,{p:1,f:-1,u:-1},'DCmass')
        for typ in range(2):
            j=k['DC',typ,p]
            sums[typ][j]+=1
            hist['J',z][typ][j]+=1
            hist['seven',4*g[0]+h[0]][typ][j]+=1
    assert len(seen)==119
    for typ,src in enumerate(sums):
        for i in ((1,2) if typ==0 else (3,)):
            for j in range(4):src.subtract(mats[0][i][j])
        row(d,src)
    return dict(hist)
def capexpr(hist,tag,z,kind):
    f,h=hist[tag,z]
    a,b=coef[kind]
    return add((a,f),(b,h))
def captests(d,tab,hist,params):
    seen=set()
    for z,l,kind in params:
        assert type(z)==int and 0<=z<400 and kind in (0,1,2,3)
        r=add((1,capexpr(hist,'J',z,kind)),(-1,lower(tab['J'][z],l,kind)))
        put(d,r,'DCsupport',seen)
def splitrow(tab,hist,tag,z,cfg):
    assert tag in ('J','seven') and type(z)==int and 0<=z<len(tab[tag])
    assert all(type(s)==int for s in cfg)
    par,l,*vals=cfg;assert par in (0,1) and 0<=l<1000
    info=tab[tag][z]
    i,j,p,f,h,o,t=info
    t=list(t)
    if par:
        v=tab[tag][conjugate(tag,z)]
        assert v[2:6]==info[2:6]
        t+=v[-1]
    gain=capexpr(hist,tag,z,par) if i==j==0 else lower(info,l,par)
    r=Counter()
    if i==j==0:
        assert len(vals)==1 and 0<vals[0]<2000
        a=Q(vals[0],1000);w=Q('.05121516')
        r.update({p:-w*a*(2-a)})
        r.update({k:-2*a*w*x for k,x in gain.items()})
        for q,_ in t:r[q]+=Q(1,1+par)
    else:
        w=Q('1.071198')
        assert len(vals)==len(t) and min(vals)>0
        r.update({k:-w*x for k,x in gain.items()})
        r[p]-=w
        for (q,alpha),v in zip(t,vals):
            r[p]+=Q(v,10000*(1+par))
            r[q]+=alpha*Q(10000,v*(1+par))
    return ceiling(r)
def tests(d,tab,hist,pack):
    seen=set()
    for tag,z,cfg in pack:
        put(d,splitrow(tab,hist,tag,z,cfg),'split'+tag+str(cfg[0]),seen)
def half_tests(d,ms,dirs):
    seen=set()
    for idx,v in dirs:
        assert type(idx)==int and 0<=idx<400 and len(v)==4 and all(type(t)==int for t in v)
        r=Counter()
        for a,b in product(range(4),repeat=2):
            r[ms[idx][a][b]]+=v[a]*v[b]
        put(d,r,'half400',seen)
def start400(d,mats):
    tab=buildtables(d)
    M=signedkeys(d[0])
    hist=capcols(d,mats,tab)
    assert len(d[0])==44720
    return tab,M,hist
def extend400(d,B,mats,data,desc):
    tab,M,hist=data
    for V,K,L,U,Q4 in desc:
        half_tests(d,M,V)
        captests(d,tab,hist,K)
        tests(d,tab,hist,L)
        append(d,B,U)
        for i,v in Q4:
            assert type(i)==int and 0<=i<34
            tcut(d,mats,i,v)
    print('Extension',len(d[0]),len(d[1]),len(d[2]),Counter(d[5][51113:]),flush=True)

