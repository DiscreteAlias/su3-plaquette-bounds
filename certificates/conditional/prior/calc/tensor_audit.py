"""Independent finite check of signed cube indexing and cap rows.

Orbit generators exchange adjacent axes, swap the faces of a single pair
and conjugate all six labels. No call to the tensor builder is needed.
"""
from collections import Counter, defaultdict
from itertools import product
from math import gcd
def orbits(d):
    bar=(0,2,1,3)
    out={}
    for w in product(range(4),repeat=2*d):
        if w in out:continue
        todo=[w]
        while todo:
            a=todo.pop()
            if a in out:
                assert out[a]==w
                continue
            out[a]=w
            todo.append(tuple(bar[u] for u in a))
            for i in range(0,len(a),2):
                todo.append(a[:i]+(a[i+1],a[i])+a[i+2:])
                if i:todo.append(a[:i-2]+a[i:i+2]+a[i-2:i]+a[i+2:])
    return out
def exact(r):
    g=gcd(*r.values())
    return {i:v//g for i,v in r.items() if v}
def tensor_audit(d,mats,ordered_key):
    k,eq,ineq,_,_,name=d
    A=orbits(3)
    B=orbits(2)
    idx=sorted(set(B.values()))
    assert len(idx)==34 and len(set(A.values()))==126
    h={tuple(y for pair in key[1] for y in pair):j for key,j in k.items()if key[0]=='faces'}
    assert set(h)==set(A.values())
    one=k['old','one']
    def cell(word):
        v=A[word];j=h[v]
        if any(a==b for a,b in zip(v[::2],v[1::2])):return {j:1}
        return {j:2,one:-1}
    assert sum(len(cell(w))==2 for w in h)==32
    assert all(cell(w)==cell(v) for w,v in A.items())
    # Contract one pair and independently sum the 7-class event list.
    group=defaultdict(Counter)
    for point in product(range(7),repeat=4):
        coarse=tuple(min(a,3) for a in point)
        for b in range(4):
            group[coarse][k[ordered_key(*point,b)]]+=1
    assert sum(sum(z.values()) for z in group.values())==9604
    for ix,w in enumerate(idx):
        t=Counter()
        for i,j in product(range(4),repeat=2):
            c=cell(w+(i,j))
            assert c==mats[ix][i][j]
            t.update(c)
        t.subtract(group[w])
        assert exact(t)==eq[12445+ix]
    z=k['old','z']
    cap=Counter({z:-1})
    higher=Counter()
    for i,j in product(range(1,4),range(4)):
        c=cell((0,0,0,0,i,j))
        cap.update(c)
        if i==3:higher.update(c)
    assert exact(cap)==eq[12479]
    rows=[]
    for line,tag in zip(ineq,name):
        if tag not in ('starMetric','circulation') or line.get(z,0)>=0:continue
        s=Counter({i:10000*v for i,v in line.items()})
        for j,v in higher.items():s[j]+=9436*v*line[z]
        rows.append(exact(s))
    assert rows==[a for a,b in zip(ineq,name)if b=='capGain'] and len(rows)==43
    print("Signed tensor replayed from 4096 words. Checked 34 slices, 35 projections and 43 cap gains.")

