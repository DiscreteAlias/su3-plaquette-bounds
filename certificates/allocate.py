"""Allocate each ordered target probability among all simultaneous inputs."""
from charge import *
from continuous import beta_weights,support,rt
@lru_cache(None)
def exact_costs(tag):
    n=4 if tag=='J' else 7
    table=[]
    for i,j in product(range(n-1),repeat=2):
        row=Counter()
        for ((a,_),(b,_)),w in zip(product(weights(tag,i),weights(tag,j)),beta_weights(i,j)):
            row[n*a+b]+=w
        assert row.keys()==costs(tag)[len(table)].keys()
        assert all(row[l]>0 and row[l]<=costs(tag)[len(table)][l] for l in row)
        table.append(row)
    return table
def fixed_gain(data,tag,z,s,x):
    tab,M,hist=data
    idx=z+(400 if tag=='J'else 16)*s
    i,j,p,f,h,o,t=tab[tag][idx]
    if s==0:return Q(dot(capexpr(hist,tag,z,0),x))
    return support(*coef[0],dot(f,x),dot(h,x),dot(o,x))
def certify_allocations(d,data,x,certs,mode):
    assert mode in (0,1)
    N=dot(d[4],x)
    num=0;budgets=0;arcs=0
    worst=Q(1)
    for tag,sz in [('J',400),('seven',16)]:
        weights0=exact_costs(tag)
        assert len(certs[tag])==sz
        for z,shares in enumerate(certs[tag]):
            acts,T=info(d[0],tag,z)
            assert len(acts)==len(shares)==len(weights0)
            spent=Counter()
            for s,(row0,part) in enumerate(zip(weights0,shares)):
                j=acts[s][0]
                assert len(part)==len(row0)
                assert data[0][tag][z+sz*s][2]==j and x[j]>0
                rhs=0
                for a,k in zip(part,sorted(row0)):
                    assert type(a)==int and a>=0
                    spent[k]+=a;arcs+=1
                    rhs+=rt(x[j]*x[T[k]]*row0[k]*Q(a,10**24))
                L=3*T_HI**2*(x[j]+(fixed_gain(data,tag,z,s,x) if mode else 0))
                assert rhs>L, (tag,z,s,float((rhs-L)/N))
                worst=min(worst,(rhs-L)/N)
                num+=1
            assert len(spent)==len(T) and max(spent.values())<=10**24
            budgets+=len(T)
    assert num==4176 and budgets==7184
    print('Simultaneous allocation verifies all positive prices, demand mode',mode,'inputs',num,'bins',budgets,'arcs',arcs,'min margin',exact_digits(worst,18))

