"""Sparse extension for a labeled coefficient matrix. No code from an earlier
archive is imported here. The bridge's compatibility tests are synthetic only.
Named data columns are per ordered atom J and total masses cnt, hist, wing.
"""
from collections import Counter,defaultdict
from itertools import combinations_with_replacement,product
from fractions import Fraction as F
from math import prod,factorial
from pathlib import Path
import gzip,json
import wing as w
from blocks import primitive,read
C=w.C

def vecs(n):
    return sorted(w.vec(a,4) for a in combinations_with_replacement(C,n))
def flip(g):return (g[0],g[2],g[1],g[3])
def jkey(e,c,a,b,g,h):
    return ('J',min((w.bar[r],w.bar[s],w.bar[t],w.bar[u],flip(i),flip(j))
        if sign else (r,s,t,u,i,j)
        for r,s,i,j in [(e,c,g,h),(c,e,h,g)]
        for t,u in [(a,b),(b,a)] for sign in (0,1)))
def menu():
    # Enumerate ordered J atoms at e=0, then sum to get a signed one-arm law.
    for c,a,b,g,h in product(C,C,C,vecs(3),vecs(3)):
        i=int(a>0);j=int(b>0)
        t=w.letter(c,i,j)[0]
        if not c and i+j==1 and max(a,b)==3:t=6
        yield c,t,g,jkey(0,c,a,b,g,h)
def freeze(obj):
    return tuple(map(freeze,obj)) if isinstance(obj,list) else obj
def lines(p):
    with gzip.open(p,'rt') as f:
        for s in f:yield freeze(json.loads(s))
def extension(keys,path,model='compact',wing_index=None):
    """keys maps existing labels to consecutive indices. The new orbit variables
    are nonnegative totals starting at len(keys). Use model compact OR position.
    Optional wing_index(binary representative) returns the index of the
    corresponding W orbit total for a vacant mark. No automatic guess about W.
    Returns the ordered new keys, list of homogeneous rows (=0), rows (>=0).
    """
    assert model in ('compact','position')
    assert sorted(keys.values())==list(range(len(keys)))
    offset=len(keys)
    new=[]
    tables=defaultdict(lambda:defaultdict(F))
    for j,(x,m,entries) in enumerate(lines(path/(model+'.jsonl.gz'))):
        new.append((model,x))
        for name,r,a,b in entries:
            if name in ('cnt','hist','4near') or (name=='wing' and wing_index is not None):
                tables[name,r][offset+j]+=F(a,b)
    for name,r in list(tables):
        d=tables[name,r]
        if name=='cnt':d[keys['cnt',r]]-=1
        if name=='hist':d[keys['hist',0,r]]-=1
        if name=='wing':
            i=wing_index(r)
            assert 0<=i<offset
            d[i]-=1
    for c,t,g,label in menu():
        r='4near',(c,t,g)
        assert r in tables
        tables[r][keys[label]]-=4
    assert len(tables)==625+(378 if model=='position' and wing_index is not None else 0)
    eq=[dict(primitive(tables[r])) for r in sorted(tables)]
    cuts=[{offset+i:a for i,a in row} for row in lines(path/(model+'_signs.jsonl.gz'))]
    return new,eq,cuts

def direct(keys):
    """No extra variables. Each row has nonnegative expectation."""
    out=[Counter(),Counter()]
    for name,i in keys.items():
        if name[0]=='cnt':
            for r,t in enumerate((7,2)):
                if name[1][t]==1:out[r][i]+=1
    for c,t,g,label in menu():
        if t==7 and g[3]==0:out[0][keys[label]]-=4
        if t==2 and g[1]+g[2]==0:out[1][keys[label]]-=4
    return list(map(dict,out))

def multi(g):return factorial(sum(g))//prod(factorial(t) for t in g)
def dot(d,x):return sum(v*x[i] for i,v in d.items())
def synthetic(path):
    # Independent uniform four-color labels. This is a positive control for
    # the table maps, with no claim about dynamics or vertex constraints.
    keys={};x=[]
    def put(k,p):
        if k in keys:assert x[keys[k]]==p
        else:keys[k]=len(keys);x.append(p)
    for e,c,a,b,g,h in product(C,C,C,C,vecs(3),vecs(3)):
        put(jkey(e,c,a,b,g,h),F(multi(g)*multi(h),4**10))
    assert len(keys)==16424
    ways=Counter()
    for c,a,b in product(C,C,C):
        if c==0:
            if a*b:t=3
            elif a+b:t=6 if max(a,b)==3 else 1
            else:t=0
        elif a*b:t=5
        elif a+b:t=4
        else:t=7 if c==3 else 2
        ways[c,t]+=1
    for h in vecs(4):put(('hist',0,h),F(multi(h),4**5))
    deg=[sum(ways[c,t] for c in C) for t in range(8)]
    for parts in combinations_with_replacement(range(8),4):
        g=w.vec(parts,8)
        put(('cnt',g),F(multi(g)*prod(deg[t] for t in parts),4**13))
    # Independently accumulate the 4096 binary words over a vacant mark.
    tally=Counter()
    for bits in product((0,1),repeat=12):
        u=tuple(tuple(bits[t:t+3]) for t in range(0,12,3))
        orb=min(tuple((c,b,a) if side else (c,a,b) for c,a,b in v)
                for v in w.reorder(u) for side in (0,1))
        tally[orb]+=3**sum(bits)
    assert len(tally)==378 and sum(tally.values())==4**12
    for z,v in tally.items():put(('binary',z),F(v,4**13))
    assert all(dot(d,x)>=0 for d in direct(keys))
    for model in ('compact','position'):
        def wk(z):return keys['binary',z]
        new,E,A=extension(keys,path,model,wk if model=='position' else None)
        ext=[]
        for u,m in read(path/(model+'.jsonl.gz')):
            if model=='compact':
                multiplicity=multi(Counter(u).values())*prod(ways[r] for r in u)
            else:
                def letters(c,a,b,t):
                    if t==6:return 1
                    if t==1:return 2
                    return 3**(a+b)
                multiplicity=prod(letters(*r) for r in u)
            ext.append(F(m*multiplicity,4**13))
        assert len(new)==len(ext) and sum(ext)==F(1,4) and min(ext)>0
        z=x+ext
        assert all(dot(d,z)==0 for d in E)
        assert all(dot(d,z)>=0 for d in A)
        z[-1]+=F(1,100)
        assert any(dot(d,z)!=0 for d in E)
        print(model, 'synthetic test',len(new),'columns',len(E),'equations',len(A),'cuts. Mass corruption detected.')
    print('Synthetic J symmetry reconstruction gives 16424 columns. No archive or physical point used.')
if __name__=='__main__':
    import sys
    synthetic(Path(sys.argv[1] if len(sys.argv)>1 else 'sparse'))

