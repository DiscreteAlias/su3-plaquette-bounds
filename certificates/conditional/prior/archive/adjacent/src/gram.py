"""Sparse positive-semidefinite tests. Every matrix entry is a linear form."""
from model import *
def tests(keys):
    from extend import wings,wingorbits
    from rows import counts
    def sq(e,c,a,b,k):return keys[(*flips(e,c,a,b),k)]
    K=range(4);H=range(4)
    hb=[0,2,1,3,4]
    def pair(e,c,t,g):
        return keys['near',min((e,c,t,g),(hb[e],hb[c],hb[t],(g[0],g[2],g[1],g[3])))]
    def bridge(e,c,t,k,l):
        e0,c0,t0=hb[e],hb[c],hb[t]
        return keys['bridge',min((e,c,t,k,l),(c,e,t,l,k),(e0,c0,t0,k,l),(c0,e0,t0,l,k))]
    def cell(M,i,j,b,a=1):
        M[i,j,b]+=a
    def upper(n,labels,events,special,mass):
        # One value of the marked label is resolved into several events.
        # Off-diagonal terms in its self-pairing are bounded by the
        # arithmetic mean of the diagonal squares of the test values.
        m=Counter()
        other=[i for i in labels if i!=special]
        for h,u in enumerate(events):
            cell(m,h,h,mass(special,special,u))
            for i,e in enumerate(other,n):
                cell(m,h,i,mass(special,e,u))
                cell(m,i,h,mass(special,e,u))
                for j,c in enumerate(other,n):
                    cell(m,i,j,mass(e,c,u))
        return n+len(other),m
    for a,b in it.combinations_with_replacement(Z,2):
        if (a,b)>tuple(sorted((bar[a],bar[b]))):continue
        for e in Z:
            yield 'seamGram',*upper(4,Z,K,e,lambda x,y,u:sq(x,y,a,b,u))
    for e,c in it.product(Z,repeat=2):
        if (e,c)>(bar[e],bar[c]):continue
        for k in K:
            yield 'singleGram',7,{(a,b,sq(e,c,a,b,k)):1 for a,b in it.product(Z,repeat=2)}
    for t in [0,1,3]:
        for e in H:
            yield 'signedGram',*upper(20,H,list(counts(3,4)),e,lambda x,y,u:pair(x,y,t,u))
    for t in [0,1,3,4]:
        yield 'bridgeGram',16,{(4*e+k,4*c+l,bridge(e,c,t,k,l)):1 for e,c,k,l in it.product(H,H,K,K)}
    # Actual patterned wings, including the case of a nonvacant mark.
    def bits(u):return sum(x<<j for j,x in enumerate(u))
    for f in range(3):
        D=defaultdict(Counter)
        for w in wingorbits():
            j=keys['wing',f,w];vs=wings(w)
            for x in vs:
                c,a,b=zip(*x)
                cell(D[c],bits(a),bits(b),j,F(1,len(vs)))
        for c in sorted(D):
            if c!=min(c[i:]+c[:i] for i in range(4)):continue
            yield 'fourGram',16,D[c]
    # Reflection in a site plane. A fixed mark and specified other wings
    # on the plane have to be vacant or unrestricted.
    for fixed in [(),(1,),(1,3)]:
        D=Counter()
        for w in wingorbits():
            j=keys['wing',0,w];vs=wings(w)
            for x in vs:
                if any(any(x[i]) for i in fixed):continue
                cell(D,bits(x[0]),bits(x[2]),j,F(1,len(vs)))
        yield 'siteGram',8,D
    # Resolve the complete binary half-star in a reflection across a leg.
    for a,b in [(0,0),(0,1),(1,1)]:
        for r in (0,1):
            D=Counter()
            for w in wingorbits():
                vs=wings(w)
                for x in vs:
                    if x[0][1:]!=(a,b):continue
                    h=1+bits(v for t in x[1:] for v in t)
                    for f in range(3):
                        key=keys['wing',f,w];u=F(1,len(vs))
                        if int(f>0)==r:
                            if x[0][0]==r:cell(D,h,h,key,u)
                            else:cell(D,h,0,key,u);cell(D,0,h,key,u)
                        elif x[0][0]!=r:cell(D,0,0,key,u)
            yield 'halfStar',513,D
    # Reflect a spatial cube across x=1/2. The four x-links are the
    # crossing faces. Either side contains its complete perpendicular face.
    def cubeorbits():
        B=range(2)
        edges=[(a,t) for a in range(3) for t in it.product(B,repeat=2)]
        perms=[]
        for v,flip in it.product(it.permutations(range(3)),it.product(B,repeat=3)):
            perm=[]
            for a,t in edges:
                p=list(t);p.insert(a,0)
                b=v.index(a)
                perm.append(edges.index((b,tuple(p[v[i]]^flip[i] for i in range(3) if i!=b))))
            perms.append(perm)
        D=defaultdict(Counter)
        for key,j in keys.items():
            if key[0]!='cube':continue
            orb=sorted({tuple(key[1][i] for i in p) for p in perms})
            for x in orb:
                left=bits(x[4:6]+x[8:10]);right=bits(x[6:8]+x[10:12])
                cell(D[x[:4]],left,right,j,F(1,len(orb)))
        for c in [(0,0,0,0),(0,0,0,1),(0,0,1,1),(0,1,1,0),(0,1,1,1),(1,1,1,1)]:
            yield 'cubeGram',16,D[c]
    yield from cubeorbits()
    # Resolve the other three parallel neighbours by position at both marks.
    for s in range(3):
        D=Counter()
        for e,c,u,v in it.product(range(2),range(2),it.product(range(2),repeat=3),it.product(range(2),repeat=3)):
            tup=min((e,c,s,u,v),(c,e,s,v,u),(e,c,s,u[::-1],v[::-1]),(c,e,s,v[::-1],u[::-1]))
            cell(D,8*e+bits(u),8*c+bits(v),keys['shared',tup])
        yield 'sharedGram',16,D
    # On the transverse site plane, each plane face weight is either one
    # or the original Wilson weight. Choose any subset of one whole wing,
    # then vary the matching restriction on the opposite wing.
    for fixed in [(),(0,),(1,),(0,1),(1,2),(0,1,2)]:
        for e0 in [0,1]:
            if e0==0 and fixed==():continue
            D=Counter()
            for w in wingorbits():
                vs=wings(w)
                for x in vs:
                    if any(x[i][k] for i in [1,3] for k in fixed):continue
                    for f in range(3 if e0 else 1):
                        cell(D,bits(x[0]),bits(x[2]),keys['wing',f,w],F(1,len(vs)))
            yield 'planeGram',8,D
def combine(M,v):
    row=Counter()
    for (i,j,k),w in M.items():
        if v[i] and v[j]:row[k]+=v[i]*v[j]*w
    return row
def loadtests(keys,params,condition):
    indexed=defaultdict(list)
    for pos,u in params:
        indexed[pos].append(u)
    for i,(name,n,M) in enumerate(tests(keys)):
        for u in indexed.pop(i,[]):
            if len(u)!=n or not all(type(x)==int for x in u):raise ValueError('invalid test')
            condition(combine(M,u),name)
    if indexed:raise ValueError('matrix index')
