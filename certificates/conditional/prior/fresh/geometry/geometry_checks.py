"""Independent torus, sign, vacancy-count and inequality checks.

Run with standard Python 3.10+ and assertions enabled. All matrix and
arithmetic checks use exact integers or fractions. This does not sample the
Wilson measure and does not use the original bundle.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from random import Random

if not __debug__:
    raise RuntimeError('Assertions required')

# A monomial determinant-one 3x3 unitary sends e_j to i^phase e_row,
# encoded by 4*row+phase at position j. The 96 matrices are noncommutative,
# with genuinely complex traces. They exercise the two interface orientations.
def monomial_group():
    for p in permutations(range(3)):
        parity=sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2
        for a,b in product(range(4),repeat=2):
            c=(2*parity-a-b)%4
            yield (4*p[0]+a,4*p[1]+b,4*p[2]+c)


G=tuple(monomial_group())
I=(0,4,8)


@lru_cache(None)
def mul(u,v):
    return tuple((u[k//4]//4)*4+(u[k//4]+k)%4 for k in v)


@lru_cache(None)
def inv(u):
    r=[0]*3
    for j,k in enumerate(u):
        r[k//4]=4*j+(-k)%4
    return tuple(r)


@lru_cache(None)
def trace(u):
    d=Counter(k%4 for j,k in enumerate(u) if j==k//4)
    return (d[0]-d[2],d[1]-d[3])


def moved(x,a,L):
    return x[:a]+((x[a]+1)%L,)+x[a+1:]


def reflected(x,a,L):
    return x[:a]+((1-x[a])%L,)+x[a+1:]


def loop(links,x,a,b,L):
    y=moved(x,a,L)
    z=moved(x,b,L)
    return mul(mul(links[x,a],links[y,b]),inv(mul(links[x,b],links[z,a])))


def check_torus(L):
    rng=Random(2093+L)
    h=L//2
    axes=range(4)
    sites=list(product(range(L),repeat=4))
    links={(x,a):rng.choice(G) for x in sites for a in axes}
    faces={(x,a,b):loop(links,x,a,b,L) for x in sites for a,b in combinations(axes,2)}
    assert len(faces)==6*L**4
    totals=[]
    endpoint_sets=[]
    for t in axes:
        def plus(x):
            return 1<=x[t]<=h
        endpoints=set()
        gauge={x:I for x in sites}
        for x in sites:
            y=moved(x,t,L)
            assert (plus(x)!=plus(y))==(x[t] in (0,h))
            assert plus(x)!=plus(reflected(x,t,L))
            if x[t] in (0,h):
                assert not endpoints.intersection((x,y))
                endpoints.update((x,y))
                # Use g_x U_xy g_y^{-1}; always choose the plus endpoint.
                if x[t]==0:
                    gauge[y]=links[x,t]
                else:
                    gauge[x]=inv(links[x,t])
        assert len(endpoints)==4*L**3
        if L==4:
            assert len(endpoints)==len(sites)
        endpoint_sets.append(endpoints)
        fixed={(x,a):mul(mul(gauge[x],u),inv(gauge[moved(x,a,L)]))
               for (x,a),u in links.items()}
        assert all(fixed[x,t]==I for x in sites if x[t] in (0,h))

        split=Counter()
        complex_example=Counter()
        for (x,a,b),u in faces.items():
            f=loop(fixed,x,a,b,L)
            assert f==mul(mul(gauge[x],u),inv(gauge[x]))
            assert trace(u)==trace(f)
            y=reflected(x,t,L)
            if t in (a,b):
                y=y[:t]+((y[t]-1)%L,)+y[t+1:]
            crossing=t in (a,b) and x[t] in (0,h)
            assert (x==y)==crossing
            if not crossing:
                assert plus(x)!=plus(y) and (y,a,b) in faces
                assert all(plus(x)==plus(moved(x,c,L)) for c in (a,b))
                split['plus' if plus(x) else 'minus']+=1
                continue
            split[x[t]]+=1
            j=b if a==t else a
            z=moved(x,t,L)
            p,m=(z,x) if x[t]==0 else (x,z)
            assert p==reflected(m,t,L) and plus(p) and not plus(m)
            kernel=mul(fixed[p,j],inv(fixed[m,j]))
            direct=(a==t)==(x[t]==0)
            assert f==(kernel if direct else inv(kernel))
            if trace(f)[1]:
                complex_example[x[t],direct]+=1

        assert split[0]==split[h]==3*L**3
        assert split['plus']==split['minus']==3*(L-1)*L**3
        assert all(complex_example[i,(t<j)==(i==0)]
                   for i in (0,h) for j in axes if j!=t)
        totals.append(sum(split.values()))

        # One near-interface cube for each transverse plane, also across
        # periodic transverse seams. Test the four crossing and two interior faces.
        for pair in combinations([a for a in axes if a!=t],2):
            for anchor in (0,L-1):
                base=tuple(0 if i==t else anchor for i in axes)
                sides=pair+(t,)
                cube=[]
                for normal in sides:
                    a,b=sorted(c for c in sides if c!=normal)
                    for x in (base,moved(base,normal,L)):
                        cube.append((x,a,b))
                        assert (x,a,b) in faces
                        if normal==t:
                            assert not (t in (a,b))
                            assert reflected(x,t,L) in (base,moved(base,t,L))
                        else:
                            assert t in (a,b) and x[t]==0
                assert len(set(cube))==6
    # Fixing two distinct directions simultaneously would be wrong:
    # there are shared vertices and even complete cycles of crossing bonds.
    for t,u in combinations(axes,2):
        assert len(endpoint_sets[t]&endpoint_sets[u])==16*L**2
        assert any(faces[x,t,u]!=I for x in sites if x[t]==x[u]==0)
    print(f"L={L}: {sum(totals)} reflected plaquette checks on four axes, "
          f"{2*L**3} crossed bonds per axis.")


def canonical(labels):
    return tuple(sorted(tuple(sorted(labels[i:i+2])) for i in range(0,len(labels),2)))


def key_binary(labels):
    return tuple(sum(t) for t in canonical(labels))


def check_orientations():
    # In a positively oriented elementary cube, the outward order on the
    # n=1 face is ((n+1)%3,(n+2)%3). Reverse that order on the n=0 face.
    def face(n,side):
        a,b=(n+1)%3,(n+2)%3
        x=tuple(side if i==n else 0 for i in range(3))
        cycle=(x,moved(x,a,2),moved(moved(x,a,2),b,2),moved(x,b,2))
        return cycle if side else cycle[::-1]

    def edges(cycle):
        return set(zip(cycle,cycle[1:]+cycle[:1]))

    def reverse(E):
        return {(v,u) for u,v in E}

    faces={(n,s):face(n,s) for n,s in product(range(3),range(2))}
    all_edges=set().union(*(edges(v) for v in faces.values()))
    assert len(all_edges)==24 and reverse(all_edges)==all_edges
    for t in range(3):
        cap=edges(faces[t,1])
        for (n,s),v in faces.items():
            if n==t:
                continue
            top={(a,b) for a,b in edges(v) if a[t]==b[t]==1}
            bottom={(moved(a,t,2),moved(b,t,2)) for a,b in edges(v)
                    if a[t]==b[t]==0}
            assert len(top)==len(bottom)==1 and reverse(top)==bottom<=cap

    for p in permutations(range(3)):
        parity=sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
        for f in product(range(2),repeat=3):
            change=(parity+sum(f))%2
            def transform(x):
                return tuple(x[p[i]]^f[i] for i in range(3))
            for (n,s),v in faces.items():
                axis=p.index(n)
                E=edges(faces[axis,s^f[axis]])
                assert edges(tuple(map(transform,v)))==(reverse(E) if change else E)

    for bar,expected in [((0,2,1,3),(126,34,32)),
                         ((0,2,1,4,3,5,6),(2130,226,923))]:
        def representative(t):
            q=tuple(sorted(t))
            conj=tuple(sorted(tuple(sorted((bar[a],bar[b]))) for a,b in t))
            return min(q,conj)
        colors=range(len(bar))
        pairs={tuple(sorted(t)) for t in product(colors,repeat=2)}
        variables={representative(t) for t in product(pairs,repeat=3)}
        slices={representative(t) for t in product(pairs,repeat=2)}
        nsigned=sum(all(a!=b for a,b in t) for t in variables)
        assert (len(variables),len(slices),nsigned)==expected
        print(f"{len(bar)} colors with conjugation: {len(variables)} coordinates, "
              f"{len(slices)} PSD slices, {nsigned} potentially signed.")
    print("All 48 oriented cube symmetries and cyclic side conventions passed.")


def check_margins():
    for colors,ntypes,nvar,nslice,nsigned in ((2,3,10,6,1),(3,6,56,21,10)):
        labels=range(colors)
        states=list(product(labels,repeat=6))
        type_set={tuple(sorted(t)) for t in product(labels,repeat=2)}
        slices={tuple(sorted(t)) for t in product(type_set,repeat=2)}
        orbits=Counter(map(canonical,states))
        assert len(type_set)==ntypes and len(orbits)==nvar and len(slices)==nslice
        assert sum(all(a!=b for a,b in t) for t in orbits)==nsigned
        for fixed in product(labels,repeat=4):
            margin=Counter(canonical(fixed+t) for t in product(labels,repeat=2))
            assert sum(margin.values())==colors**2
            assert all(margin[tuple(sorted(list(canonical(fixed))[:2]+[t]))]
                       ==(1 if t[0]==t[1] else 2) for t in type_set)
        print(f"{colors} colors: {nvar} cube coordinates, {nslice} PSD slices, "
              f"{nsigned} potentially signed coordinates.")
    ordered=list(product((0,1),repeat=6))
    keys=sorted(set(map(key_binary,ordered)))
    def coefficients(predicate):
        cnt=Counter(key_binary(t) for t in ordered if predicate(t))
        return tuple(cnt[k] for k in keys)
    # r x z c b d e g h j
    assert coefficients(lambda t:True)==(1,6,3,12,12,3,8,12,6,1)
    assert coefficients(lambda t:t[0])==(0,1,1,4,6,2,4,8,5,1)
    assert coefficients(lambda t:t[:5]==(0,0,0,0,1))==(0,1,1,0,0,0,0,0,0,0)
    for s,target in [
        ("0000",(1,2,1,0,0,0,0,0,0,0)),
        ("0001",(0,1,0,2,1,0,0,0,0,0)),
        ("0011",(0,0,1,0,2,1,0,0,0,0)),
        ("0101",(0,0,0,1,0,0,2,1,0,0)),
        ("0111",(0,0,0,0,1,0,0,2,1,0)),
        ("1111",(0,0,0,0,0,1,0,0,2,1))]:
        assert coefficients(lambda t:t[:4]==tuple(map(int,s)))==target


def check_algebra():
    rng=Random(41)
    for _ in range(800):
        r,x,z,c,b,d=[Q(rng.randrange(100),100) for i in range(6)]
        p,D,S,O=r+2*x+z,x+z,x+2*c+b,z+2*b+d
        assert p*z-D**2==r*z-x*x and z*O-(z+b)**2==z*d-b*b
        assert x*z*(D*O-(S-D)**2)==(x*D*(z*d-b*b)+4*z*D*(x*b-c*c)
                                     +(x*(b-z)-2*z*c)**2)
        # Ordered vacancy/active Cauchy split of p+S.
        assert ((p-D)*(p+S)-(p-D+x+c)**2
                ==(r+x)*(z+b)-(x+c)**2)
        assert D*(S+O)-(D+c+b)**2==(x+z)*(b+d)-(c+b)**2

    # Branch with an interior optimum. Saturate the original C bound
    # using r above its minimum; this is an algebraic table only.
    for i,j in product(range(1,11),repeat=2):
        a,h=Q(i,17),Q(j,19)
        D,O=a*a,h*h
        y=a*h/(2*a+h)
        z=y*y
        x,b=D-z,y*h-z
        c=2*a*a*h*(a+h)/(2*a+h)**2
        d=(h-y)**2
        p=(D/y)**2+Q(1,9)
        r=p-2*D+z
        assert min(r,x,z,c,b,d)>=0 and r*z>x*x
        assert c*c==x*b and b*b==z*d
        assert (x+2*c+b-D)**2==D*(z+2*b+d)==D*O

    # Boundary optimum, p=1, D=1/8, m=sqrt(pO)=2/9.
    p,D,m=Q(1),Q(1,8),Q(2,9)
    z=D*D
    x,b=D-z,D*(m-D)
    r,c,d=p-2*D+z,x/3,(m-D)**2
    S=x+2*c+b
    assert r*z==x*x and c*c==x*b and b*b==z*d
    assert m*m==p*(z+2*b+d) and m-S==Q(1,6)**2
    assert S>m-S+Q(1,6)*m and D==p*S/(p+m+Q(2,6))

    # The stronger family excludes a point passing all old C and R tests
    # as well as all ordinary trial scales (h3=0). It is not a Wilson sample.
    p,s,o,f,D=map(Q,('.436','.438','.075','.051','.062'))
    S,O=s/4,o/2
    assert p+s+o+f==1 and 0<D<p and p*O>=S*S and (S-D)**2<=D*O
    J=(p-D)*(p+S)
    K=D*(S+O)
    assert (p+S)**2-J-K<=0 or ((p+S)**2-J-K)**2<=4*J*K
    q=S+O+f
    gain=Q('.102430320503')*(p+Q('.363408767956')*D)**2/p
    assert q==Q('.198') and f>gain and q>4*gain
    k,lam,u=map(Q,('.7','1','.14'))
    cut=((1-2*lam*u)*D-k*S+lam*u*u*p
         +k*k*O/(4*(1-k)*(1-lam*(1-k))))
    assert cut==Q('-.0015894')
    print("Determinant identities, sharp cases and rational separation passed.")


if __name__=='__main__':
    assert len(G)==len(set(G))==96
    assert all(mul(x,inv(x))==I for x in G)
    assert any(mul(x,y)!=mul(y,x) for x,y in product(G,repeat=2))
    for L in (4,6,8):
        check_torus(L)
    check_margins()
    check_orientations()
    check_algebra()
    print("PASS")
