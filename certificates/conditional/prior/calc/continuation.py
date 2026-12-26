"""Directions of the joint-table and cube forms, and an exact failing event."""
from verifynew import *
from follow import minors
from cuts import load
def check_event(d,pt):
    g,h=(1,0,2,0),(2,0,1,0)
    n=dot(d[4],pt)
    def val(a,b):return F(pt[d[0][state('J',0,0,a,b,g,h)]],n)
    p=val(0,0);S=sum(val(a,0)for a in range(1,4))
    O=sum(val(a,b)for a,b in product(range(1,4),repeat=2))
    assert S==sum(val(0,a)for a in range(1,4))
    f=p-4*S+4*O
    assert F('-.000109052740')<f<F('-.000109052739') and p*O<S*S
    print('Linked witness fails the next (1,-2) direction',g,h,'value',f,'decimal',float(f))
def further(d,B,mats,W,P,m):
    for arms,ts,js,E in W:
        append(d,B,arms)
        for i,u in ts:
            assert type(i)==int and 0<=i<34
            tcut(d,mats,i,u)
        assert all(type(a)==int and 0<=a<1000 and b==c==0 for a,b,c in js)
        conditional(d,js)
        assert all(kind=='M' for kind,idx,lst in E)
        load(d[0],E,lambda r,t:row(d,r,t))
    channel_rows(d,P)
    minors(d,m)
    print('Additional rows by kind',Counter(d[5][49211:]))

