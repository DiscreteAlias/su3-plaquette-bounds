"""Independent table budgets from ordered state counts and exact equation reduction."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd
from face_debit import square_groups
C=range(4)
Z=range(7)
COARSE=(0,2,1,3,4)
FINE=(0,2,1,4,3,5,6)
G=[x for x in product(C,repeat=4) if sum(x)==3]
BITS=list(product(range(2),repeat=3))
EXT={'X':C,'R':BITS,'J':G,'seven':C,'U':list(product(BITS,range(2)))}

def sq(e,c,a,b,q):
    return min((m[e],m[c],*sorted((m[a],m[b])),q) for m in (Z,FINE))

def conj(g):return g[0],g[2],g[1],g[3]

def cell(tag,x,y,u,v,g,h):
    a,b=sorted((u,v))
    m=FINE if tag=='seven' else COARSE
    def canon(e,c,i,j,k,l):
        return min((e,c,i,j,k,l),(c,e,i,j,l,k))
    def rev(g):
        if tag=='R':return g[::-1]
        if tag=='U':return (g[0][::-1],g[1])
        return g
    forms=[canon(x,y,a,b,g,h)]
    if tag in ('U','R'):forms.append(canon(x,y,a,b,rev(g),rev(h)))
    dual=[]
    for e,c,i,j,z,w in forms:
        if tag=='J':z,w=conj(z),conj(w)
        dual.append(canon(m[e],m[c],*sorted((m[i],m[j])),z,w))
    return tag,min(forms+dual)

def others(k):
    n=Counter()
    for x,y,u,g in product(C,C,C,G):
        n[k['near',min((x,y,u,g),(COARSE[x],COARSE[y],COARSE[u],conj(g)))]]+=1
    yield 'near',n
    n=Counter()
    for x,y,u,g,h in product(C,C,range(5),C,C):
        n[k['bridge',min((m[a],m[b],m[u],s,t) for m in (COARSE,Z) for a,b,s,t in [(x,y,g,h),(y,x,h,g)])]]+=1
    yield 'bridge',n
    n=Counter()
    for x,y,u,g,h in product(range(2),range(2),range(3),BITS,BITS):
        n[k['shared',min((a,b,u,s[::t],v[::t])for t in (-1,1) for a,b,s,v in [(x,y,g,h),(y,x,h,g)])]]+=1
    yield 'shared',n
    for tag,ex in EXT.items():
        L=Z if tag=='seven' else C
        yield tag,Counter(k[cell(tag,*z)] for z in product(L,L,L,L,ex,ex))

def prove(rows,child,parent):
    """Eliminate over integers, choosing the largest child coordinate available."""
    pivots={}
    def pivot(r):
        return max(r,key=lambda j:(j in child,j))
    def reduce(src):
        cur=dict(src)
        while cur:
            j=pivot(cur)
            if j not in pivots:break
            v=pivots[j]
            x,y=cur[j],v[j]
            g=gcd(x,y)
            x//=g
            y//=g
            if y!=1:cur={i:p*y for i,p in cur.items()}
            for i,p in v.items():
                q=cur.get(i,0)-p*x
                if q:cur[i]=q
                else:cur.pop(i,None)
        return cur
    for r in rows:
        z=reduce(r)
        if z:pivots[pivot(z)]=z
    residual={**child,**{j:-w for j,w in parent.items()}}
    for j in sorted(pivots,key=lambda j:(j in child,j),reverse=True):
        if j not in residual:continue
        src=pivots[j]
        scale=Q(residual[j],src[j])
        for i,v in src.items():
            q=residual.get(i,0)-scale*v
            if q:residual[i]=q
            else:residual.pop(i,None)
    assert not residual, list(residual.items())[:4]

def tables(d):
    k,e,a,c,t,n=d
    fam={j:key[0] if isinstance(key[0],str) else 'sq' for key,j in k.items()}
    by=defaultdict(list)
    for r in e:by[frozenset(fam[j] for j in r)].append(r)
    def rows(*tags):return by[frozenset(tags)]
    def cols(tag):return {i for i,z in fam.items() if z==tag}
    sqmass=Counter(k[sq(*p)] for p in product(Z,Z,Z,Z,C))
    assert dict(sqmass)==t and sum(sqmass.values())==9604
    tb={'sq':sqmass,**dict(others(k))}
    for tag in ('wing','hist','vertex','cube','cnt','position'):tb[tag]=dict.fromkeys(cols(tag),1)
    for child,parent in [('wing','sq'),('hist','sq'),('vertex','sq'),('cube','wing'),('near','sq'),
                         ('bridge','sq'),('shared','wing'),('seven','sq'),('X','sq'),('J','X'),
                         ('R','X'),('U','R'),('position','cnt')]:
        prove(rows(child,parent),tb[child],tb[parent])
    old={key[1]:j for key,j in k.items() if key[0]=='old'}
    one=old['one']
    assert {one:1,**{j:-v for j,v in t.items()}} in rows('old','sq')
    # Eliminate every old square functional on the actual square equivalence classes.
    groups=square_groups(k,e,t)
    bounds={}
    for r in rows('old','sq'):
        i,=set(r)&cols('old')
        vals=Counter()
        for key,j in k.items():
            if j not in t:continue
            assert r.get(j,0)==r.get(k[key[:4]+(0,)],0)
            vals[groups[j]]+=Q(-r.get(j,0),4*r[i])
        bounds[i]=vals
    assert all(0<=v<=bounds[one][q] for vals in bounds.values() for q,v in vals.items())
    assert {**tb['cnt'],one:-1,old['q']:1} in rows('cnt','old')
    u=old['U']
    assert any(u in r and all(j in tb['cnt'] and 0<=Q(-w,r[u])<=1 for j,w in r.items() if j!=u)
               for r in rows('old','cnt'))
    z=old['z']
    cap,=[r for r,label in zip(a,n) if label=='zCap']
    assert cap[z]==-1 and set(cap)-{z}<=set(bounds)
    for q,v in bounds[one].items():assert 0<=sum(w*bounds[j][q] for j,w in cap.items() if j!=z)<=v
    assert set(bounds)|{z,u}==set(old.values())
    assert {k['y',]:10000,k['floor',]:-10000} in a
    assert {rj for r,label in zip(a,n) if label=='caps' for rj in r if r=={one:1,rj:-1}}==cols('faces')
    # Direct ordered disintegration over the two signed histograms at vacant marks.
    p=Counter(k[cell('J',0,0,0,0,g,h)]for g,h in product(G,G))
    assert len(p)==119 and sum(p.values())==400 and all(w==tb['J'][j] for j,w in p.items())
    dc=Counter()
    checks=[]
    for j,m in p.items():
        i,l=(k['DC',r,j]for r in (0,1))
        checks.append({j:1,i:-1,l:-1})
        dc[i]+=m
        dc[l]+=m
    assert [r for r,z in zip(a,n) if z=='DCmass']==checks
    tb['DC']=dc
    for tag,T in tb.items():assert set(T)==cols(tag) and min(T.values())>0
    assert set(fam.values())==set(tb)|{'old','y','floor','faces','sl'}
    print('Exact probabilities. Table sizes and sums', {tag:(len(T),sum(T.values())) for tag,T in tb.items()})
    return tb
