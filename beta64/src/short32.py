"""Check the central 9.49% obstruction with no solver and no inherited LP rebuild."""
from check_path31 import Quick,read
import tensor32,live31,eliminate32,multipath32,corner32
from fractions import Fraction as F
from collections import Counter
def corner(s,z):
    # d=5, vacant and occupied conditions alternating, measured at either edge.
    g=corner32.sets(s,2,5,1);h=corner32.sets(s,2,5,2)
    def total(v,b):
        return F(sum(a*z[j]for (t,u),r in v.items()if u[b]for j,a in r.items()),z[s.one])
    a=total(g,0);b=total(h,2)
    print('Corner at bits 1 and 2',float(a),float(b),'difference',float(a-b))
    assert a-b>F(736,10**6)
def ratio(R,z,detail=False):
    assert max(R)<41924
    a=sum(v*z[j]for j,v in R.items()if v>0)
    b=sum(-v*z[j]for j,v in R.items()if v<0)
    assert b>a>0
    if detail:
        scale=max(map(abs,R.values()))*z[2889]
        print('Supply, demand, ratio, deficit',float(F(a,scale)),float(F(b,scale)),float(F(b,a)),float(F(b-a,scale)))
    return F(b,a)
def proof():
    s=Quick();z=read('witrich31')
    assert len(s.k)==41924 and s.one==2889
    corner(s,z)
    multipath32.check(s,z)
    s.limits=[1]*len(s.k)
    live31.append(s,live31.plans(s))
    assert len(s.rows)==593
    rec=read('tensorgram32')[4]
    print('Coupled sources',[(d,J)for d,J,X,code in rec[0]])
    tensor32.append(s,[rec])
    plan=read('cut32')[2]
    assert [i for i,q in plan]==[118686,119165,130013]
    cut=[[i-118607 if i<120089 else 593,q]for i,q in plan]
    print('Summands',[(s.tags[i],v)for i,v in cut])
    R=eliminate32.reduce(s,cut)
    assert len(R)==136 and ratio(R,z,True)>F(10949,10000)
    assert all(sum(v*z[i]for i,v in R.items())<0 for z in [read('witrepair32')])
    print('SHARED TENSOR OBSTRUCTION PASS')
if __name__=='__main__':proof()
