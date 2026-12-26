"""Independent projection and cap checks on the emitted integer matrices."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd,lcm

C=range(4)
Z=range(7)
bar=(0,2,1,3,4)
bar7=(0,2,1,4,3,5,6)
bits=list(product(range(2),repeat=3))
ext=list(product(bits,range(2)))
G=[g for g in product(C,repeat=4) if sum(g)==3]

def weighted(terms):
    out=Counter()
    for scale,u in terms:
        for j,v in u.items():out[j]+=v*scale
    return {j:v for j,v in out.items() if v}

def canon(r):
    scale=lcm(*(w.denominator for w in r.values()))
    z={j:int(scale*w) for j,w in r.items() if w}
    assert z
    g=gcd(*z.values())
    return tuple(sorted((j,w//g) for j,w in z.items()))

def square(e,c,a,b,n):
    return min((w[e],w[c],w[p],w[q],n)for w in (bar7,Z) for p,q in [(a,b),(b,a)])

def images(tag,t):
    e,c,a,b,g,h=t
    def extimage(x):
        if tag=='J' and dual:return x[0],x[2],x[1],x[3]
        if tag=='R' and rev:return x[::-1]
        if tag=='U' and rev:return x[0][::-1],x[1]
        return x
    for dual,rev in product((0,1),range(2 if tag in ('R','U') else 1)):
        m=(bar7 if tag=='seven' else bar) if dual else Z
        for u,v,x,y in [(e,c,g,h),(c,e,h,g)]:
            for i,j in [(a,b),(b,a)]:
                yield m[u],m[v],m[i],m[j],extimage(x),extimage(y)

def key(tag,*args):
    return tag,min(images(tag,args))

def mass(label):
    family=label[0]
    if family in ('wing','position','hist','cnt','cube','vertex'):return 1
    if family=='near':
        e,c,a,g=label[1]
        return len({(e,c,a,g),(bar[e],bar[c],bar[a],(g[0],g[2],g[1],g[3]))})
    if family in ('bridge','shared'):
        e,c,a,g,h=label[1]
        if family=='shared':
            return len({(u,v,x[::s],y[::s]) for s in (1,-1) for u,v,x,y in [(e,c,g,h),(c,e,h,g)]})
        return len({(m[u],m[v],m[a],x,y) for m in (bar,Z) for u,v,x,y in [(e,c,g,h),(c,e,h,g)]})
    assert family in ('J','R','X','U','seven')
    return len(set(images(family,label[1])))

def prove(target,rows):
    """Reduce target to zero using only actual equalities with signed rational multiples."""
    counts=Counter(j for r in rows for j in r)
    rank={j:i for i,j in enumerate(sorted(counts,key=lambda x:(counts[x],x)))}
    pivots={}
    def reduce(v):
        v=dict(v)
        while v:
            j=min(v,key=rank.__getitem__)
            if j not in pivots:return j,v
            factor=Q(v[j],pivots[j][j])
            for i,z in pivots[j].items():
                val=v.get(i,0)-factor*z
                if val:v[i]=val
                else:v.pop(i,None)
        return None,v
    for r in rows:
        j,v=reduce(r)
        if v:pivots[j]=v
    assert not reduce(target)[1]

def caps(d):
    k,e,a,c,total,n=d
    tag={j:'sq' if isinstance(label[0],int) else label[0] for label,j in k.items()}
    eq=defaultdict(list)
    for r in e:eq[frozenset(tag[j] for j in r)].append(r)
    def rows(*tags):return eq[frozenset(tags)]
    norm=Counter(k[square(i,j,u,v,l)] for i,j,u,v,l in product(Z,Z,Z,Z,C))
    assert norm==total and len(norm)==2888 and sum(norm.values())==9604
    assert set(norm)=={j for j,t in tag.items() if t=='sq'}
    tbl={'sq':norm}
    for child,parent in [('wing','sq'),('hist','sq'),('near','sq'),('bridge','sq'),('vertex','sq'),
                         ('shared','wing'),('cube','wing'),('X','sq'),('J','X'),('R','X'),('seven','sq'),('U','R')]:
        tbl[child]={j:mass(label) for label,j in k.items() if tag[j]==child}
        assert min(tbl[child].values())>=1
        prove(weighted([(1,tbl[child]),(-1,tbl[parent])]),rows(child,parent))
    old={label[1]:j for label,j in k.items() if label[0]=='old'}
    one=old['one']
    assert {one:1,**{j:-v for j,v in norm.items()}} in rows('old','sq')
    # Collapse only literal equalities of four-term sums.
    mu=defaultdict(list)
    for label,j in k.items():
        if tag[j]=='sq':mu[label[:4]].append(j)
    group={j:min(js) for js in mu.values() for j in js}
    identity={min(js):set(js) for js in mu.values()}
    for r in rows('sq'):
        if set(r.values())!={1,-1} or len(r)!=8:continue
        p,q=({j for j,w in r.items() if w==s} for s in (1,-1))
        if p!=identity.get(min(p)) or q!=identity.get(min(q)):continue
        x,y=group[min(p)],group[min(q)]
        if x!=y:group={j:x if w==y else w for j,w in group.items()}
    assert len(set(group.values()))==226
    bounds={}
    for r in rows('old','sq'):
        i,=[j for j in r if tag[j]=='old']
        vals=Counter()
        for js in mu.values():
            w,={Q(-r.get(j,0),r[i]) for j in js}
            vals[group[min(js)]]+=w
        bounds[i]=vals
    p={old[s]:w for s,w in zip(('one','q','o','a','h','f'),(1,-4,1,1,2,3))}
    assert weighted((w,bounds[j]) for j,w in p.items())=={group[k[0,0,0,0,0]]:1}
    assert all(0<=w<=bounds[one][j] for massrow in bounds.values() for j,w in massrow.items())
    z=old['z']
    assert any(r=={**p,z:-1} and kind=='zCap' for kind,r in zip(n,a))
    tbl['cnt']={j:1 for j,t in tag.items() if t=='cnt'}
    assert {**tbl['cnt'],one:-1,old['q']:1} in rows('old','cnt')
    u=old['U']
    ru=next(r for r in rows('old','cnt') if u in r)
    assert all(j in tbl['cnt'] and 0<=Q(-w,ru[u])<=1 for j,w in ru.items() if j!=u)
    assert set(bounds)|{z,u}==set(old.values())
    tbl['position']={j:1 for j,t in tag.items() if t=='position'}
    assert weighted((1,r) for r in rows('position','cnt'))==weighted([(1,tbl['position']),(-1,tbl['cnt'])])
    faceids={j for j,t in tag.items() if t=='faces'}
    assert len(faceids)==126
    assert [r for r,g in zip(a,n) if g=='caps']==[{one:1,j:-1} for j in sorted(faceids)]
    assert set(tag.values())==set(tbl)|{'faces','old','sl','y','floor'}
    assert {k['y',]:10000,k['floor',]:-10000} in [r for r,g in zip(a,n) if g=='energy']
    print('Checked 15 table budgets, 126 signed caps, old coordinates and energy.')
    return tbl

def token(c,a,b):
    if c:
        t=(2 if c<3 else 7) if a==b==0 else (5 if a*b else 4)
    elif a*b:t=3
    else:t=(6 if max(a,b)==3 else 1) if a+b else 0
    return c,int(bool(a)),int(bool(b)),t

def hist(v):return tuple(v.count(c) for c in C)

def projections(d,B,M):
    k,e,a,c,t,n=d
    ordered=[]
    # A fixed first wing over all 32 actions. Equal stabilizer sizes give uniform orbit mass.
    near=defaultdict(Counter)
    side=defaultdict(Counter)
    other=defaultdict(Counter)
    gram=defaultdict(Counter)
    words=set()
    alphabet={token(*v) for v in product(C,repeat=3)}
    for (family,*arg),idx in k.items():
        if family!='position':continue
        seed,=arg
        assert 39934<=idx<44356 and set(seed)<=alphabet
        xs=set()
        for turn,rev,swap,dual in product(C,[1,-1],range(2),range(2)):
            w=[]
            for j in C:
                u,p,q,h=seed[(turn+j*rev)%4]
                w.append(((bar[u] if dual else u),*( (q,p) if swap else (p,q) ),h))
            xs.add(tuple(w))
        assert min(xs)==seed and not words.intersection(xs)
        words.update(xs)
        binary=min(tuple((int(bool(u)),p,q) for u,p,q,_ in w) for w in xs)
        types=[u[3] for u in seed]
        other['wing',0,binary][idx]=1
        other['cnt',tuple(types.count(i) for i in range(8))][idx]=1
        wt=Q(1,len(xs))
        for w in xs:
            lab=tuple(l[0] for l in w)
            vec=tuple(int(bool(x)) for x in lab[1:])
            vac=int(not any(p or q for _,p,q,_ in w[1:]))
            near[w[0][0],w[0][3],hist(lab[1:])][idx]+=wt
            side[w[0],(vec,vac)][idx]+=wt
            other['hist',0,hist(lab)][idx]+=wt
            if lab in B:
                i,j=(sum(2**r*w[r][s] for r in C) for s in (1,2))
                gram[lab,i,j][idx-39934]+=wt
    assert len(words)==18**4 and len(side)==288 and len(near)==260
    for label,r in other.items():r[k[label]]-=1
    for c,i,j,g,h in product(C,C,C,G,G):
        u=token(c,i,j)
        near[c,u[3],g][k[key('J',0,c,i,j,g,h)]]-=1
    for c,i,j,g,h in product(C,C,C,ext,ext):
        side[token(c,i,j),g][k[key('U',0,c,i,j,g,h)]]-=1
    assert Counter(canon(r) for r in [*near.values(),*other.values()])==Counter(tuple(sorted(r.items())) for r in e[11442:12445])
    expected=sorted(set(map(canon,side.values())))
    assert len(expected)==120 and e[12480:]==list(map(dict,expected))
    assert len(gram)==34*256 and all(dict(gram[lab,i,j])==b[i][j] for lab,b in B.items() for i,j in product(range(16),repeat=2))
    # Signed opposite pairs, ordered cap sum, higher cap correction.
    def rep(pts):
        return min(tuple(sorted(tuple(sorted((s[u],s[v]))) for u,v in pts)) for s in (bar,C))
    planes=sorted({rep(((i,j),(p,q))) for i,j,p,q in product(C,repeat=4)})
    one=k['old','one']
    z=k['old','z']
    cap=Counter({z:-1})
    hi=Counter()
    BINS=((0,),(1,),(2,),(3,4,5,6))
    for b,(x,y) in enumerate(planes):
        r=Counter()
        for i,j in product(C,C):
            pts=(x,y,(i,j))
            idx=k['faces',rep(pts)]
            cell={idx:1} if any(u==v for u,v in pts) else {idx:2,one:-1}
            assert M[b][i][j]==cell
            r.update(cell)
            if b==0 and i:
                cap.update(cell)
                if i==3:hi.update(cell)
        for w in product(*(BINS[u] for u in x+y),C):r[k[square(*w)]]-=1
        assert dict(canon(r))==e[12445+b]
    assert len(planes)==34 and dict(canon(cap))==e[12479]
    gains=[]
    for kind,r in zip(n,a):
        if kind in ('circulation','starMetric') and r.get(z,0)<0:
            gains.append(dict(canon(weighted([(1,r),(Q(9436,10000)*r[z],hi)]))))
    assert len(gains)==43 and gains==[r for kind,r in zip(n,a) if kind=='capGain']
    print('Verified 1,003 positional links, 288 U cells yielding 120 ordered equations, 34+34 blocks, 35 face links and 43 cap gains.')
