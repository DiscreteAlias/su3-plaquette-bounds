"""Additional pricing tests using the SU(3) trace discriminant."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np

if not __debug__:
    raise SystemExit('Enable assertions.')
if __name__=='__main__':
    sys.path.insert(0,str(Path(__file__).resolve().parent))
import delete35 as d
import proved
import trace39
from graph19 import read

@lru_cache(None)
def polynomial(contact):
    assert type(contact) is int and 0<abs(contact)<=60
    r=Q(contact,20)
    # (X+3)^2 + r^2(X+3) + r(10+6X+chi_8)
    co=[x+r*r*y+r*z for x,y,z in zip(
        (11,7,7,1,1,2), (3,1,1,0,0,0), (10,6,6,0,0,1), strict=True)]
    return tuple([tuple(sorted([v/a,v/b])) for v,(a,b) in zip(co,proved.alphas(),strict=True)]+[(Q(0),Q(0))])

@lru_cache(None)
def bounds(code, contact):
    w=polynomial(contact)
    _,groups,_=d.grouping(code)
    co=[]
    for D,T in groups:
        if 6 in T:
            co.append((0,0))
        else:
            lo,hi=d.times(*(w[i] for i in D),*((1/d.a[i][1],1/d.a[i][0]) for i in T))
            co.append((int(lo*d.S//1),int(-(-hi*d.S//1))))
    return co

def row(plan):
    (code, anchor, contact), v = plan
    if type(code) is int or anchor!=2:
        return trace39.row(plan)
    assert type(code) is str and len(code)==4 and 'D' in code and set(code)<=set('TDI')
    assert len(v)==7*3**code.count('T') and all(type(i) is int and abs(i)<=10000 for i in v)
    A=[proved.tensor('T' if f=='T' else 'I') for f in code]
    x=np.array(v,dtype=np.int64).reshape([7]+[m.shape[1] for m in A])
    mag=max(map(abs,v))**2
    assert mag and 7**6*3**4*mag<2**63
    y=np.multiply.outer(x,x).transpose(0,5,1,6,2,7,3,8,4,9)
    for m in A:
        y=np.tensordot(y,m,axes=([2,3],[1,2]))
    sub,_,codes=d.grouping(code)
    co=bounds(code,contact)
    p=np.zeros(len(codes),dtype=np.int64)
    np.add.at(p,sub,y.ravel())
    out=[0]*1523
    for j in np.flatnonzero(p):
        i,g=codes[j]
        if i<1523:
            z=int(p[j])
            out[i]+=z*co[g][int(z>0)]
    n=proved.baseidx()[1]
    return {4735+i:r for i,t in enumerate(out)
            if t and (r:=proved.ceil(t*10**14,int(n[i])*d.S*mag))}

def checks(keys,tag):
    proved.setkeys(keys)
    plans=read('cuts'+tag)
    rows=[row(t)for t in plans]
    assert len(rows)==len(set(tuple(sorted(r.items())) for r in rows))
    print(tag,len(rows),'directions, with',sum(t[0][1]==2 and type(t[0][0]) is str for t in plans),'discriminant tests')
    return rows


def append(s):
    from benchmark36 import dot
    assert len(s.rows)==171079
    new=checks(s.k,'edge39')
    assert len(new)==75
    point=read('point38')
    assert sum(dot(r,point)<0 for r in new)==34
    s.rows.extend(new)
    s.tags.extend(['edge39']*len(new))
    assert len({tuple(sorted(r.items())) for r in s.rows[-198:]})==198


def after_refit(s,last='fine39'):
    from benchmark36 import dot
    assert len(s.rows)==171154
    assert last in ('full39','fine39')
    old=read('point38')
    for tag,count,bad in [('full39',85,48),('fine39',73,40)]:
        new=checks(s.k,tag)
        assert len(new)==count and sum(dot(r,old)<0 for r in new)==bad
        s.rows.extend(new)
        s.tags.extend([tag]*count)
        if tag==last:
            break
    assert len({tuple(sorted(r.items())) for r in s.rows[170956:]})==len(s.rows)-170956
