"""Conditional reflected arm matrices and an exact sign test. Standard library.
This operates on the orbit masses in wing.py, with empty marked link.
"""
from collections import Counter,defaultdict
from itertools import product
from fractions import Fraction as F
from math import lcm,gcd
import gzip,json,sys
from pathlib import Path
import wing as w
C=w.C
bits=tuple(product(range(2),repeat=4))
def rep(c):
    dual=tuple(w.bar[i] for i in c)
    return min(v for u in (c,dual) for v in w.reorder(u))
def canon_signs(c):
    # simultaneous charge conjugation and D4 only
    return {v for z in (c,tuple(w.bar[i] for i in c)) for v in w.reorder(z)}
def key(s):
    c=tuple(r[0] for r in s)
    a=sum(r[1]<<i for i,r in enumerate(s))
    b=sum(r[2]<<i for i,r in enumerate(s))
    return c,a,b
def read(path):
    with gzip.open(path,'rt') as h:
        for line in h:
            x,m,r=json.loads(line)
            yield tuple(tuple(y) for y in x),m
def build(path):
    # Matrix entries map column ID to a Fraction multiplying its total orbit mass.
    R={q for q in product(C,repeat=4) if rep(q)==q}
    assert sum(len(canon_signs(q)) for q in R)==256
    blocks={c:[[{} for b in bits] for a in bits] for c in sorted(R)}
    seen=set()
    for j,(x,m) in enumerate(read(path/'position.jsonl.gz')):
        orbit=set(w.images(x))
        assert len(orbit)==m and min(orbit)==x
        assert not orbit.intersection(seen)
        seen.update(orbit)
        for (c,a,b),r in Counter(key(s) for s in orbit).items():
            if c in R:blocks[c][a][b][j]=F(r,m)
    assert len(seen)==18**4
    for c,B in blocks.items():
        for i in range(16):
            for j in range(16): assert B[i][j] and B[i][j]==B[j][i]
    return blocks

def primitive(d):
    """Clear denominators with a positive scale. Never flip the sign."""
    den=lcm(*(v.denominator for v in d.values()))
    a={k:int(den*v) for k,v in d.items() if v}
    g=gcd(*a.values()) or 1
    return tuple(sorted((k,v//g) for k,v in a.items()))
def cut(B,v):
    """An exact linear row for any integer direction v. Output times masses >= 0."""
    assert len(v)==16 and all(type(i)==int for i in v)
    d=defaultdict(F)
    for i,x in enumerate(v):
        for j,y in enumerate(v):
            if x*y:
                for k,p in B[i][j].items():d[k]+=p*x*y
    return primitive(d)

def compact_rows(path):
    """Product tests with a sign per opposite label. They factor through the small system."""
    test=defaultdict(dict)
    for j,(x,m) in enumerate(read(path/'compact.jsonl.gz')):
        orbit={x,w.conjugate(x)}
        assert len(orbit)==m
        for u in orbit:
            eta=w.hist(u)
            for mask in range(1,16):
                # A sole active leg contributes odd parity. Two active legs give even parity.
                z=sum((mask>>c)&1 for c,t in u if t in (1,4,6))
                d=test[eta,mask]
                d[j]=d.get(j,F())+F((-1)**z,m)
    rows={primitive(d) for d in test.values() if min(d.values())<0}
    return sorted(rows)

def export(path,blocks):
    with gzip.open(path/'leg_matrices.jsonl.gz','wt') as f:
        for c,B in blocks.items():
            data=[[i,j,[[k,v.numerator,v.denominator] for k,v in sorted(B[i][j].items())]]
                for i in range(16) for j in range(i,16)]
            print(json.dumps([c,data],separators=(',',':')),file=f)
    rows=compact_rows(path)
    with gzip.open(path/'compact_signs.jsonl.gz','wt') as f:
        for row in rows:print(json.dumps(row,separators=(',',':')),file=f)
    print('Compact signed product rows',len(rows))
    # Every Walsh character of the four leg bits. The semi-infinite test is stronger.
    directions=[tuple((-1)**((i&mask).bit_count()) for i in range(16)) for mask in range(1,16)]
    cuts={cut(B,v) for B in blocks.values() for v in directions}
    cuts=sorted(r for r in cuts if r and min(v for _,v in r)<0)
    with gzip.open(path/'position_signs.jsonl.gz','wt') as f:
        for row in cuts:print(json.dumps(row,separators=(',',':')),file=f)
    print('Positional fixed sign rows',len(cuts))

def toy(path,blocks):
    # A strictly positive law on the indicated support. Compare to a uniform product.
    # All four opposites are fundamental. Each is independently + or - in the reference.
    old=Counter();small=Counter();pos=Counter()
    def vals(word):
        c,a,b=key(word)
        if any(x not in (1,2) for x in c): return 0
        return 2-(-1)**(c.count(2)+a.bit_count()+b.bit_count())
    for c in product((1,2),repeat=4):
        for a,b in product(bits,repeat=2):
            s=tuple((i,x,y,w.letter(i,x,y)[0]) for i,x,y in zip(c,a,b))
            p=vals(s);assert p in (1,3)
            change=p-2
            sub=w.unpack(s)
            old['binary',tuple((int(i!=0),x,y) for i,x,y,_ in s)]+=change
            old['cnt',w.ct(sub)]+=change
            old['hist',w.hist(sub)]+=change
            for j in range(4):
                old['marked',j,c,a[j],b[j]]+=change
                flag=all(a[k]==b[k]==0 for k in range(4) if k!=j)
                old['flag',j,c[j],a[j],b[j],flag]+=change
            small[min(tuple(sorted(sub)),w.conjugate(sub))]+=p
            pos[min(w.images(s))]+=p
    assert not any(old.values()) and sum(pos.values())==sum(small.values())==8192
    P=[pos[x] for x,m in read(path/'position.jsonl.gz')]
    S=[small[x] for x,m in read(path/'compact.jsonl.gz')]
    assert sum(P)==sum(S)==8192
    for c,B in blocks.items():
        for i in range(16):
            for j in range(16):
                z=sum(v*P[k] for k,v in B[i][j].items())
                z0=(2-(-1)**(c.count(2)+i.bit_count()+j.bit_count())) if all(x in (1,2) for x in c) else 0
                assert z==z0
    B=blocks[1,1,1,1];v=[(-1)**i.bit_count() for i in range(16)]
    q=sum(v[i]*v[j]*a*P[k] for i in range(16) for j in range(16)
          for k,a in B[i][j].items())/8192
    assert q==F(-1,32)
    assert sum(P[j]*a for j,a in cut(B,v))<0
    # All-plus and all-minus share an orbit. Half of its mass is all-plus.
    q0=F(sum(m*(-1)**sum(t==4 for _,t in word) for word,m in small.items()
              if all(c==1 for c,t in word)),2*8192)
    assert q0==q
    assert any(sum(S[j]*a for j,a in row)<0 for row in compact_rows(path))
    print('Same binary, count, histogram, marked-wing and local flag marginals as uniform product.')
    print('Exact reflected form on all-plus opposites',q,'for both models. Negative as designed.')
if __name__=='__main__':
    d=Path(sys.argv[1] if len(sys.argv)>1 else 'sparse')
    blocks=build(d)
    print('Conditional 16 by 16 matrices',len(blocks),'after transverse symmetries and charge conjugation')
    toy(d,blocks)
    if '--export' in sys.argv[2:]:export(d,blocks)
