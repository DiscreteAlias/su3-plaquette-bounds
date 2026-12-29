"""Generate the small Gram blocks by local real intertwiners, with exact signs.
Each stored number (sgn, q) denotes sgn * sqrt(q). All arithmetic is rational.
"""
from collections import Counter,defaultdict
from functools import cache
from itertools import product,combinations
from math import prod
from fractions import Fraction as Q
from elementary27 import data,d,images
if not __debug__:raise SystemExit("Enable assertions")
bar=(0,2,1,4,3,5)
trial=(0,1,2,2,1,0)
def choices(x,y): # irreducible constituents of dual(x) tensor y, in the elementary test order
    if not x:return (y,)
    if not y:return (bar[x],)
    if x==y:return (0,5)
    return (x,y+2)
def eps(i,j,k):
    return ((i-j)*(j-k)*(k-i))//2
def dot(v,w):return sum(x*w.get(i,0)for i,x in v.items())
@cache
def vector(x,y,r):
    # A representative vector in each corner representation.
    assert r in choices(x,y)
    if not x or not y or r in (3,4):return {(0,0):1}
    if r==0:return {(k,k):1 for k in range(3)}
    if r==5:return {((1,0)if y==1 else (0,1)):1}
    return {(i,j):eps(i,j,0)for i,j in product(range(3),repeat=2) if eps(i,j,0)}
@cache
def cg(sign,x,A,k,i):
    # First tensor factor of the edge map is the inserted 3 or bar3.
    # The second output is the squared divisor of the displayed raw column.
    a,b=(x,A) if sign==1 else (bar[x],bar[A])
    assert b in images[a]
    if a==0:return {k:1},1
    if b==2:return {j:eps(k,i,j) for j in range(3)if eps(k,i,j)},2
    if b==3:
        v=Counter({(k,i):Q(1,2)});v[i,k]+=Q(1,2)
        return v,1
    if b==0:return {0:int(k==i)},3
    assert b==5
    v=Counter({((k,i)if sign==1 else (i,k)):1})
    if k==i:
        for l in range(3):v[l,l]-=Q(1,3)
    return v,1
@cache
def column(sign,x,y,A,B,r):
    c=vector(x,y,r);Z=Counter()
    for (i,j),b in c.items():
        for k in range(3):
            L,h=cg(sign,x,A,k,i)
            R,g=cg(sign,y,B,k,j)
            for m,l in L.items():
                for n,p in R.items():Z[m,n]+=b*l*p
    return {a:q for a,q in Z.items()if q},dot(c,c)*h*g
def contract(sign,w,f,eta):
    V=[];factor=Q(1);reference=Q(1)
    for i in range(4):
        x,y=w[i-1],w[i];A,B=f[i-1],f[i];r=eta[i]
        v,g=column(sign,x,y,A,B,r)
        V.append(v);factor*=Q(d[y],d[B]*g)
        if sign==1:
            h=data[x,y,A,B][choices(x,y).index(r)]
            assert dot(v,v)==g*h
            reference*=Q(d[y],d[B])*h
    norm=factor*prod(dot(v,v) for v in V)
    if sign==1:assert norm==reference
    return V,factor,norm
def value(v,w):
    z=prod(dot(a,b)for a,b in zip(v[0],w[0],strict=True))
    return ((z>0)-(z<0),z*z*v[1]*w[1])
def ref(w,eta):
    V=[vector(w[i-1],w[i],eta[i])for i in range(4)]
    return V,Q(1,prod(dot(v,v)for v in V))
def build():
    nodes=defaultdict(set);edges=defaultdict(dict);leaves=defaultdict(lambda:defaultdict(dict))
    for w in product(range(3),repeat=4):
        for eta in product(*(choices(w[i-1],w[i])for i in range(4))):
            nodes[eta].add(w)
            assert all((trial[w[i]]-trial[w[i-1]])%3==trial[eta[i]]for i in range(4))
            for sign in (1,-1):
                out=lambda r:images[r] if sign==1 else [bar[j] for j in images[bar[r]]]
                for f in product(*(out(r)for r in w)):
                    v=contract(sign,w,f,eta)
                    if not v[2]:continue
                    if max(f)<3:
                        a=value(v,ref(f,eta))
                        assert a[1]==v[2]
                        edges[eta][w,f]=a
                    else:leaves[eta][f][w]=v
    for eta,C in nodes.items():
        assert len(C)<=3
        for w,f in combinations(C,2):
            assert edges[eta][w,f]==edges[eta][f,w]
        for f,H in leaves[eta].items():
            assert len(H)<=2
            for w in H:assert w in C and all(trial[i]!=trial[j]for i,j in zip(w,f))
    return nodes,edges,leaves
def run():
    nodes,edges,leaves=build()
    count=Counter();overlap=Counter();sizes=Counter();phase=Counter();link=Counter();example=None;sample=None
    for eta,C in sorted(nodes.items()):
        count[len(C)]+=1
        if len(C)==3:
            w=sorted(C)
            phase[prod(edges[eta][x,y][0]for x,y in combinations(w,2))]+=1
        for f,H in leaves[eta].items():
            rank=1
            if len(H)==2:
                x,y=sorted(H);a,b=H[x],H[y];sgn,m2=value(a,b)
                q=m2/(a[2]*b[2]);assert 0<=q<=1
                if q!=1:rank+=1
                k=sum(f[i-1]==f[i]==eta[i]==5 for i in range(4))
                assert q==Q(4,49)**k
                overlap[q]+=1
                phase0=sgn*edges[eta][x,y][0];link[phase0]+=1
                if rank==2 and example is None:example=eta,x,y,f,a[2],b[2],sgn,q,edges[eta][x,y]
                if phase0<0 and sample is None:sample=eta,x,y,f,a[2],b[2],sgn,q,edges[eta][x,y]
            sizes[len(H)+rank]+=1
    print('corner sectors',len(nodes),'core sizes',count,'phase on triangles',phase)
    print('nonempty high words per sector, total',sum(sizes.values()),'clique orders',sizes)
    print('two-parent squared cosines',overlap,'loop signs',link)
    print('order four example',example,'sign example',sample)
    assert count=={1:242,2:55,3:27} and phase=={1:27}
    assert sizes=={2:3128,3:175,4:87} and link=={1:262}
    assert overlap=={Q(4,49)**k:n for k,n in enumerate((175,64,18,4,1))}
    H=leaves[0,0,0,5][5,5,5,5]
    assert len(H)==2 and all(v[2]==Q(7,8)for v in H.values())
    assert Q(7,8)*(1+Q(2,7))==Q(9,8)
    print('BOTH SIGNS PASS')
