"""Conditional fifth-face gains on fixed input labels at six."""
from extra import *
from mixed import A,TA,step
from law import G
from channels import split
from math import ceil
gain=F(2965,10000)
def directed_check():
    c=3*T_HI*(1+gain)
    lo=min(sum(A[J] for J in step((d-j,j),b))/(A[d-j,j]+TA)
        for b in (False,True)for d in range(1,10)for j in range(d+1))
    assert lo>c and 5*(2-c)>c and F(9,6)*(3-c)>c-1
    print('Directed minimum through degree 9',float(lo),'threshold',float(c))
def events(keys,tag):
    co=tag=='J'
    assert co or tag=='seven'
    N=range(4 if co else 7)
    for i,j in product(range(3 if co else 6),repeat=2):
        for g,h in product(G if co else range(4),repeat=2):
            s=lambda e,c,a,b: keys[state(tag,e,c,a,b,g,h)]
            p=s(i,j,0,0)
            S=Counter(s(i,j,a,0)for a in N if a)
            O=Counter(s(i,j,a,b)for a,b in product(N,N) if a and b)
            targets=[(s(a,b,1,1),x*y)for a,x in split(i,co)for b,y in split(j,co)]
            yield i,j,p,S,O,targets
def diagram(z):
    # z stores only discrete choices for the proof. Round all lower row coefficients downward on the cost side.
    k=F(z,1000)
    assert 0<=k<1
    return k,-k*k/(4*(1-k))
def chrow(d,info,cfg):
    i,j,p,S,O,targets=info
    k,b=diagram(cfg[0])
    if i==j==0:
        assert len(cfg)==2 and 0<cfg[1]<2000
        l=F(cfg[1],1000)
        # target is 1111 and its coefficient includes t^{-2} in the generic expansion.
        v=F(5121516,10**8)
        assert v<9*T_LO**6
        r=add((1,{targets[0][0]:1}),(-v*(2*l-l*l),{p:1}),(-2*v*l*gain*k,S),(-2*v*l*gain*b,O))
    else:
        assert len(cfg)==1+len(targets) and all(type(v)==int and v>0 for v in cfg[1:])
        w=F(1071198,1000000)
        assert w<6*T_LO**2
        r=add((-w,{p:1}),(-w*gain*k,S),(-w*gain*b,O))
        for (t,f),u in zip(targets,cfg[1:]):
            v=F(u,10000)
            r[p]+=v
            r[t]+=f/v
    return {j:ceil(a*10**10) for j,a in r.items() if a}
def channel_rows(d,pack):
    seen=set()
    for tag,index in pack:
        table=list(events(d[0],tag))
        for j,cfg in index:
            assert type(j)==int and 0<=j<len(table)
            z=blocks.primitive(chrow(d,table[j],cfg))
            if z not in seen:
                d[2].append(dict(z));d[5].append('gain'+tag);seen.add(z)
