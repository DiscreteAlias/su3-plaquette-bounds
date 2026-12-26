#!/usr/bin/env python3
"""Exact periodic boundary, orientation and sharpness tests. No archive required.

Use a single nontrivial square crossing two seams of the spatial torus.
Its uniform translations, signed spatial frames and global conjugates make
an invariant, Gauss-compatible distribution. This tests combinatorics,
without asserting that this distribution is the Wilson cut law.
"""
from collections import Counter
from itertools import product, permutations

def check(test, msg):
    if not test:
        raise ArithmeticError(msg)

def run(n):
    axes=(0,1,2)
    dirs=tuple((i,s) for i in axes for s in (-1,1))
    def step(p,d):
        i,s=d
        return tuple((a+(j==i)*s)%n for j,a in enumerate(p))
    def back(d):
        return d[0],-d[1]
    def edge(p,q):
        return frozenset((p,q))
    def star(p,x,y,z):
        q=step(p,x)
        square=(edge(p,q),edge(step(p,y),step(q,y)),edge(q,step(q,y)),edge(p,step(p,y)))
        other=set()
        for d in (z,back(y),back(z)):
            r=step(p,d)
            t=step(q,d)
            other.update((edge(r,t),edge(t,q),edge(r,p)))
        return set(square),other
    def reflect(p):
        return (p[0],(1-p[1])%n,p[2])
    def reflected(edges):
        return {edge(*map(reflect,e)) for e in edges}
    # A canonical frame suffices for incidence because all other frames
    # are torus isometries. Cross-check the common links by endpoint sets.
    p=(0,0,0)
    x,y,z=[(i,1) for i in axes]
    s,l=star(p,x,y,z)
    t,r=star(step(p,y),x,back(y),z)
    u,b=star(p,y,x,z)
    check(s==t==u and len(s)==4 and len(l)==len(r)==len(b)==9,'sizes')
    check(not (s&l or s&r or s&b or l&r),'parallel overlap')
    check(l&b=={edge(p,step(p,d)) for d in (z,back(z))},'perpendicular overlap')
    check(reflected(l)==r,'paired nine-edge exterior')
    check(all(1<=q[1]<=n//2 for e in r for q in e),'right half')
    check(all(not 1<=q[1]<=n//2 for e in l for q in e),'left half')
    ends=[a%n for b0 in (0,n//2) for a in (b0,b0+1)]
    check(len(set(ends))==4,'crossing planes')
    # Put an oriented 6 on a single elementary loop crossing x and z seams.
    v=(n-1,0,n-1)
    links=Counter()
    for d in (x,z,back(x),back(z)):
        w=step(v,d)
        links[v,w]=1
        links[w,v]=-1
        v=w
    check(v==(n-1,0,n-1),'cycle closure')
    tab=Counter()
    B=D=E=V=0
    # +1 and -1 below stand for 6 and its conjugate, not for fundamental labels.
    for p,axes1,sign,cj in product(product(range(n),repeat=3),permutations(axes),
                                   product((-1,1),repeat=3),(-1,1)):
        x,y,z=zip(axes1,sign)
        q=step(p,x)
        def label(p,q):
            return cj*links[p,q]
        def side(d):
            v=step(p,d)
            w=step(q,d)
            return (label(w,v),label(q,w),label(v,p))
        wings=[side(d) for d in (y,z,back(y),back(z))]
        if sum(links[p,step(p,d)]!=0 for d in dirs)==2:
            V+=1
        e=label(p,q)
        c,a,b=wings[0]
        T=sum(wings[j][2]!=0 for j in (1,3))
        tab[(*[int(v!=0) for v in (e,c,a,b)],T)]+=1
        if e and e==b:D+=1
        if e and e==-b:E+=1
        if not e and sum(int(v!=0) for w in wings for v in w)==1:
            for (c,a,b) in wings:
                if b:
                    check(label(p,step(p,back(x)))==b,'initial continuation')
                    B+=1
                if a:
                    check(label(q,step(q,x))==-a,'terminal continuation')
                    B+=1
    check(3*B==2*V and V==384,'extra row saturation on an isolated square')
    check(B==8*D>0 and E==0,('continuation and sign control',B,D,E))
    check(sum(tab.values())==96*n**3,'normalization')
    check(all(tab[m,c,a,b,t]==tab[b,a,c,m,t]
              for m,c,a,b,t in product((0,1), (0,1),(0,1),(0,1),range(3))),'involution')
    examples=[tab[z] for z in [(1,0,0,0,1),(0,0,0,1,1),(0,0,1,0,1)]]
    check(examples==[64,64,0],('wrong map control',examples))
    print('L =',n,'frames',sum(tab.values()),'original/correct/wrong',examples,
          'B / equal continuation / opposite-sign continuation',B,D,E)
for n in (4,6):
    run(n)
print('PASS exact periodic incidence, reflection geometry, and two falsifying controls')
