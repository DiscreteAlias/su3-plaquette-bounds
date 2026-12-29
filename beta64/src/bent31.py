"""A simple bent test separating the cross demand from both same-weight diagonal demands."""
from crossgeo31 import *
def build(data,which):
    assert which in (0,1,2)
    R=Counter()
    for a in (0,4,8):
        for b in (0,4,8):
            t=(27 if a==0 else 1)*(27 if b==0 else 1)
            for f,p in enumerate((H,O)):
                j,q=data[f,12,a,b];R[j]-=p*q*t
            g=(Q(2,3)if a==b==4 else (Q(3,2)if a==b==8 else Q(1)))
            for i,u in ((1,g/2),(2,1/(2*g))):
                v=u if not which else int(which==i)
                j,q=data[2,12+i,a+i,b+i];R[j]+=v*q*t
    return nb.norm({k:nb.ceil(v,GRID)for k,v in R.items()if v})

def values(data,z,one):
    R=Counter()
    for a in (0,4,8):
        for b in (0,4,8):
            t=(27 if a==0 else 1)*(27 if b==0 else 1)
            for f,p in enumerate((H,O)):
                j,q=data[f,12,a,b];R['demand']+=p*q*t*z[j]
            g=(Q(2,3)if a==b==4 else (Q(3,2)if a==b==8 else Q(1)))
            for i,u in ((1,g/2),(2,1/(2*g))):
                j,q=data[2,12+i,a+i,b+i];R['cross']+=u*q*t*z[j]
                R[i]+=q*t*z[j]
    print({k:float(v/one)for k,v in R.items()})
    assert R['cross']<R['demand']<min(R[1],R[2])and R[1]==R[2]

def append(s,plan):
    assert plan==[0]
    s.ge('bent31',build(wing.positions(s),0))
    return 1
