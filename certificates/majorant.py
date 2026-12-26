"""Rational upper support valid for every eta, R and every admissible alpha."""
from allocate import *
def dominate(g,ev,x,cfg):
    p,sg,o=ev
    assert len(cfg)==1+len(g)*2 and all(type(c)==int for c in cfg)
    k,*values=[Q(i,10**17) for i in cfg]
    u=values[:len(g)];v=values[len(g):]
    assert 0<=k<=1 and all(0<=a<=1 for a in u) and min(v)>0
    m=min(g)
    O=dot(o,x)
    total=m*O*k*k/4
    a,b=0,0
    for j,z,t,r in zip(sg,u,v,g):
        w=x[j]*z*z
        a+=w*(2+t+1/t)
        b+=x[j]*(1-z)**2
        total+=w*(r+t*(r-m))
    assert a<=x[p] and 4*b<=(2*k-k*k)*O,(p,cfg,float(a/x[p]),float(4*b/O-(2*k-k*k)))
    return total
def certify_complete(d,data,x,certs):
    n=0;budgets=0;arcs=0;better=0
    N=dot(d[4],x); worst=Q(1)
    for tag,sz in [('J',400),('seven',16)]:
        costs0=exact_costs(tag)
        gains=strength(tag,0)
        assert len(certs[tag])==sz
        for z,(shares,bounds) in enumerate(certs[tag]):
            acts,T=info(d[0],tag,z)
            assert len(acts)==len(bounds)==len(shares)==len(costs0)
            spent=Counter()
            for s,(ev,row0,part,cfg) in enumerate(zip(acts,costs0,shares,bounds)):
                j=ev[0]
                assert len(part)==len(row0)
                assert data[0][tag][z+sz*s][2]==j and x[j]>0
                rhs=0
                for a,k in zip(part,sorted(row0)):
                    assert type(a)==int and a>=0
                    spent[k]+=a;arcs+=1
                    rhs+=rt(x[j]*x[T[k]]*row0[k]*Q(a,10**24))
                coarse=fixed_gain(data,tag,z,s,x)
                fine=dominate(gains,ev,x,cfg)
                better+=int(fine>coarse)
                L=3*T_HI**2*(x[j]+max(coarse,fine))
                assert rhs>L, (tag,z,s,float((rhs-L)/N))
                worst=min(worst,(rhs-L)/N)
                n+=1
            assert len(spent)==len(T) and max(spent.values())<=10**24
            budgets+=len(T)
    assert (n,budgets,arcs)==(4176,7184,12304)
    print('All directed prices, amplitudes and common-R signed supports pass.', n,'inputs',budgets,'budgets',arcs,'terms',better,'using signed majorant. Margin',exact_digits(worst,18))
