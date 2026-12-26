"""Independent arithmetic for the 24 December 2026 Adjacent finite model.

Use python3 -B audit.py <path to the unpacked Adjacent archive>. Only the LP
row order and coefficients come from the released generator. All decoding,
marginal comparisons, positive definite matrices, channel comparisons,
spectral enclosures, row evaluation and residual accounting are local.
No optimization libraries. Assertions are intentionally enabled.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations, product
from functools import cache
from math import factorial, isqrt
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Run without optimization flags")
HERE = Path(__file__).resolve().parent
ROOT = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else HERE.parent/'deeper'/'reviewed'
STEM = 'bgcshrpwf'
Z, C, I, B = range(7), range(4), range(3), range(2)
LEG = list(product(B,repeat=3))
REP = [(0,0),(1,0),(0,1),(2,0),(0,2),(1,1)]
dual = [0,2,1,4,3,5,6]
rev = [0,2,1,3,4]
def load(kind):
    return json.loads((ROOT/'results'/STEM/(kind+'.json')).read_text())
def sign(g):return (g[0],g[2],g[1],g[3])
def cls(i):return min(i,3)
def occ(i):return int(bool(i))
def group(i):return int(i>0)+int(i>2)
def bits(t):return sum(int(c)<<i for i,c in enumerate(t))
def bin4(j):return tuple(int(j==i) for i in C)
def comp(s,k):
    return sorted({tuple(t.count(i) for i in range(k)) for t in combinations_with_replacement(range(k),s)})
def sq(e,c,a,b,k):
    return min((h[e],h[c],h[i],h[j],k) for h in [Z,dual] for i,j in [(a,b),(b,a)])
def near(e,c,t,g):return ('near',min((e,c,t,g),(rev[e],rev[c],rev[t],sign(g))))
def bridge(e,c,t,k,l):
    return ('bridge',min((h[a],h[b],h[t],r,s) for h in [range(5),rev] for a,b,r,s in [(e,c,k,l),(c,e,l,k)]))
def shared(e,c,t,u,v):
    return ('shared',min((a,b,t,r[::z],s[::z]) for z in (1,-1) for a,b,r,s in [(e,c,u,v),(c,e,v,u)]))

# Laurent polynomials on (x,y,1/(xy)). Character coefficients are the
# dominant monomials of the product with the Weyl alternant Delta.
delta = {(2,1):1, (1,-1):-1, (1,2):-1, (-1,1):1, (-1,-2):1, (-2,-1):-1}
chi = [{(0,0):1},{(1,0):1,(0,1):1,(-1,-1):1},{(-1,0):1,(0,-1):1,(1,1):1}]
def conv(a,b):
    z=Counter()
    for (p,q),r in a.items():
        for (u,v),w in b.items():z[p+u,q+v]+=r*w
    return {k:v for k,v in z.items() if v}
for i,j in [(1,1),(2,2),(1,2)]:
    t=Counter(conv(chi[i],chi[j]))
    t.subtract(chi[0 if i!=j else 3-i])
    chi.append(+t)
assert list(map(lambda t:sum(t.values()),chi))==[1,3,3,6,6,8]
@cache
def products(v):
    if not v:return delta
    return conv(products(v[:-1]),chi[v[-1]])
def admissible(v):
    t=tuple(sorted(i for p in v for i in p if i))
    if t.count(6)>=2:return True
    p=products(tuple(i for i in t if i!=6))
    if 6 not in t:return p.get((2,1),0)>0
    return any(a>b>0 and a>=5 and s>0 for (a,b),s in p.items())
def conjugate(v):
    return tuple(sorted(tuple(sorted(dual[i] for i in p)) for p in v))
@cache
def vertices():
    return [v for v in combinations_with_replacement(combinations_with_replacement(Z,2),3) if v<=conjugate(v) and admissible(v)]
@cache
def wings():
    # All four cyclic offsets and both senses, with a simultaneous leg swap.
    o=defaultdict(list)
    for w in product(LEG, repeat=4):
        u=min(tuple((w[i][0],w[i][1+z],w[i][2-z]) for i in [(h+s*j)%4 for j in C]) for h,s,z in product(C,[1,-1],B))
        o[u].append(w)
    return o
@cache
def cubes():
    # Generate group action on undirected pairs of cube vertices.
    pts=list(product(B,repeat=3))
    edges=[tuple(sorted((p,p[:a]+(1,)+p[a+1:]))) for a in I for p in pts if p[a]==0]
    actions=[]
    for order,r in product(permutations(I),pts):
        image={p:tuple(p[order[i]]^r[i] for i in I) for p in pts}
        actions.append(tuple(edges.index(tuple(sorted((image[p],image[q])))) for p,q in edges))
    assert len(set(actions))==48
    o=defaultdict(list)
    for w in product(B,repeat=12):
        u=min(tuple(w[i] for i in v) for v in actions)
        o[u].append(w)
    return o

def decode():
    keys={}
    def take(k):keys.setdefault(k,len(keys))
    for e,c,a,b,k in product(Z,Z,Z,Z,C):take(sq(e,c,a,b,k))
    for key in [('y',),('old','one'),('floor',)]:take(key)
    for j in range(84):take(('sl',len(keys)))
    for s in 'q o a h f U Q z sigma ft fh h1'.split():take(('old',s))
    for g in comp(4,8):take(('cnt',g))
    for e,g in product([0,1,2,5],comp(4,4)):take(('hist',e,g))
    assert len(keys)==3457
    for f,w in product(I,sorted(wings())):take(('wing',f,w))
    for w in sorted(cubes()):take(('cube',w))
    for v in vertices():take(('vertex',v))
    for e,c,g,t in product(C,C,comp(3,4),C):take(near(e,c,t,g))
    for p in product(C,C,range(5),C,C):take(bridge(*p))
    for p in product(B,B,I,LEG,LEG):take(shared(*p))
    assert (len(wings()),len(cubes()),len(vertices()),len(keys))==(378,144,1523,7586)
    return keys

# Rebuild the laws in units of 1/(48 * norm) to allow true orbit weights.
def tables(keys,x):
    assert len(keys)==len(x) and min(x)>=0 and all(type(t)==int for t in x)
    value={k:48*x[j] for k,j in keys.items()}
    def recover(tag,orbits,classes):
        return {(f,w):value[(tag,f,u) if f is not None else (tag,u)]//len(orb)
                for f in classes for u,orb in orbits.items() for w in orb}
    W=recover('wing',wings(),I)
    U={w:t for (f,w),t in recover('cube',cubes(),[None]).items()}
    M={p:value[sq(*p)] for p in product(Z,Z,Z,Z,C)}
    N={p:value[near(*p)] for p in product(C,C,C,comp(3,4))}
    D={p:value[bridge(*p)] for p in product(C,C,range(5),C,C)}
    S={p:value[shared(*p)] for p in product(B,B,I,LEG,LEG)}
    norm=value['old','one']
    assert norm>0
    assert all(sum(law.values())==norm for law in (W,U,M,N,D,S))
    def code(t):
        c,a,b=t
        return (0,1,3,2,4,5)[3*c+a+b]
    def bucket(v):return tuple(sorted(sum(occ(i) for i in p) for p in v))
    def marginal(law,fn):
        d=Counter()
        for u,t in law.items():d[fn(*u)]+=t
        return d
    m=lambda e,c,a,b,k:(group(e),occ(c),occ(a),occ(b),k)
    assert marginal(M,m)==marginal(W,lambda f,w:(f,*w[0],3-sum(t[0] for t in w[1:])))
    c6=Counter()
    for g in comp(4,8):
        c6[g[0],g[1]+g[6],g[2]+g[7],*g[3:6]]+=value['cnt',g]
    assert c6==marginal({(f,w):v for (f,w),v in W.items() if f==0},lambda f,w:tuple(sum(code(t)==i for t in w) for i in range(6)))
    inc=marginal(W,lambda f,w:(occ(f),*w[0],w[1][2]+w[3][2]))
    for (i,c,a,b,t),v in inc.items():assert inc[b,a,c,i,t]==v
    assert marginal(W,lambda f,w:(occ(f),*w[:2]))==marginal(U,lambda *r:(r[0],(r[2],r[6],r[4]),(r[1],r[10],r[8])))
    ang=Counter()
    end=Counter()
    for v in vertices():
        h=value['vertex',v]
        for q in [v,conjugate(v)]:
            for j,p in enumerate(q):
                rem=q[:j]+q[j+1:]
                for i in p:
                    end[group(i),bucket(rem)]+=h//12
                    for pair in rem:
                        for z in pair:ang[i,dual[z]]+=h//48
    assert end==marginal(W,lambda f,w:(f,tuple(sorted((w[0][2]+w[2][2],w[1][2]+w[3][2])))))
    assert ang==marginal(M,lambda e,c,a,b,k:(e,b))
    def legs(a,b):return a if a==b and a<3 else 3 if not (a and b) else 4
    assert marginal(N,lambda e,c,t,g:(e,c,t,g[0]))==marginal(M,lambda e,c,a,b,k:(cls(e),cls(c),min(legs(a,b),3),k))
    assert marginal(D,lambda e,c,t,k,l:(e,c,t,k))==marginal(M,lambda e,c,a,b,k:(cls(e),cls(c),legs(a,b),k))
    for e,c,g in product(C,C,comp(3,4)):
        h=tuple(a+b for a,b in zip(g,bin4(c)))
        assert 4*sum(N[e,c,t,g] for t in C)==h[c]*value['hist',e if e<3 else 5,h]
    assert marginal(S,lambda e,c,t,u,v:(e,c,t,u))==marginal(W,lambda f,w:(occ(f),w[0][0],sum(w[0][1:]),tuple(t[0] for t in w[1:])))
    assert marginal(S,lambda e,c,t,u,v:(e,c,t,3-sum(u),3-sum(v)))==marginal(D,lambda e,c,t,k,l:(occ(e),occ(c),[0,2,2,1,2][t],k,l))
    assert marginal(S,lambda e,c,t,u,v:(e,c,t,u[0],v[0]))==marginal(U,lambda *r:(r[0],r[2],r[4]+r[6],r[1],r[3]))
    return value,W,U,M,N,D,S,norm

def spectral(n=66):
    # Backward Horner evaluation of n! * sum_{j<=n} f^j/j! where
    # f=chi3+conj(chi3). No SU(3) tensor walk is used.
    fac=factorial(n)
    f=chi[1]|chi[2]
    h={(0,0):fac}
    for i in range(n,0,-1):
        v=conv(h,f)
        assert all(t%i==0 for t in v.values())
        h={k:t//i for k,t in v.items()}
        h[0,0]=h.get((0,0),0)+fac
    a=conv(delta,h)
    d=conv(a,f)
    # |sum of six alternant coefficients| <= 6 times the positive
    # exponential tail. With the extra f in the derivative add a factor 6.
    err=6*Q(6**(n+1),n+1)/(1-Q(6,n+2))
    def elem(p,q):
        j=p+q+2,q+1
        return a[j],d[j]
    a0,d0=elem(0,0)
    a1,d1=elem(1,0)
    tlo=(a1-err)/(3*(a0+err)); thi=(a1+err)/(3*(a0-err))
    dlo=((d1-6*err)/(a1+err)-(d0+6*err)/(a0-err))/6
    dhi=((d1+6*err)/(a1-err)-(d0-6*err)/(a0+err))/6
    assert Q('.4225317396')<tlo<thi<Q('.4225317397')
    assert Q('.1535517389')<dlo<dhi<Q('.1535517390')
    assert Q('.409721282008')<72*tlo**6<72*thi**6<Q('.409721282009')
    @cache
    def ratios(i,coarse):
        # Multiply irreps by the defining character via the alternating
        # character formula rather than the released successor function.
        p,q=REP[i]
        root=(p+q+2,q+1,0)
        alt=Counter()
        for x,y,z in permutations(root):
            alt[x-z,y-z]+=1 if (x,y,z) in (root,root[1:]+root[:1],root[2:]+root[:2]) else -1
        edges=conv(alt,chi[1])
        choices=[(u-v-1,v-1) for (u,v),r in edges.items() if u>v>0 and r]
        dim=lambda p,q:(p+1)*(q+1)*(p+q+2)//2
        assert sum(dim(*j) for j in choices)==3*dim(p,q)
        out=[]
        for j in choices:
            code=REP.index(j) if j in REP else 6
            lo=Q(dim(*j)**2,3*dim(p,q)**2)*(elem(p,q)[0]-err)/(elem(*j)[0]+err)
            assert lo>0
            out.append((cls(code) if coarse else code,lo))
        return out
    print('Weyl series order',n,'t, delta, 72 t^6, u threshold',*[float(z) for z in [tlo,dlo,72*tlo**6,tlo+72*tlo**6*dlo]])
    return tlo,thi,dlo,dhi,ratios

def zeros(n):return [[0]*n for i in range(n)]
def upper(labels,tags,chosen,P):
    # Fill the refined block, then the unresolved block, then cross terms.
    rest=[i for i in labels if i!=chosen]
    m=len(tags)
    a=zeros(m+len(rest))
    for h,u in enumerate(tags):
        a[h][h]=P(chosen,chosen,u)
        for i,j in enumerate(rest,m):
            a[h][i]=a[i][h]=P(chosen,j,u)
    for i,j in enumerate(rest,m):
        for k,l in enumerate(rest,m):a[i][k]=sum(P(j,l,u) for u in tags)
    return a

def positive(a,shift):
    # Exact symmetric elimination in rational arithmetic after subtracting
    # a positive multiple of the identity. Return the smallest pivot.
    n=len(a)
    assert all(len(row)==n for row in a)
    assert all(a[i][j]==a[j][i] for i in range(n) for j in range(i))
    m=[row.copy() for row in a]
    p=[]
    for i in range(n):
        d=m[i][i]-shift
        if d<=0:return d
        p.append(d)
        for j in range(i+1,n):
            mult=m[j][i]/d
            for k in range(i+1,j+1):m[j][k]-=mult*m[k][i]
    return min(p)

def matrices(data):
    value,W,U,M,N,D,S,norm=data
    cnt=Counter()
    raw=Counter()
    perms=Counter()
    pivots={}
    shift=Q(norm,10**20)
    def test(tag,a):
        p=positive(a,shift)
        assert p>0,(tag,float(p/norm))
        pivots[tag]=min(pivots.get(tag,norm),p)
        cnt[tag]+=1
        raw[tuple(map(tuple,a))]+=1
        perms[tuple(sorted(tuple(sorted(row)) for row in a))]+=1
    # Ordered labels, with only the listed symmetry reductions applied.
    for e,c,k in product(Z,Z,C):
        if (e,c)<=(dual[e],dual[c]):
            test('leg',[[M[e,c,i,j,k] for j in Z] for i in Z])
    for a,b in combinations_with_replacement(Z,2):
        if (a,b)>tuple(sorted((dual[a],dual[b]))):continue
        for i in Z:test('count',upper(Z,C,i,lambda e,c,u:M[e,c,a,b,u]))
    for t,i in product((0,1,3),C):
        test('signed',upper(C,comp(3,4),i,lambda e,c,u:N[e,c,t,u]))
    for t in (0,1,3,4):
        test('paired',[[D[e,c,t,k,l] for c,l in product(C,C)] for e,k in product(C,C)])
    for t in I:
        test('position',[[S[e,c,t,u,v] for c,v in product(B,LEG)] for e,u in product(B,LEG)])
    # All ordered patterns of the four wings per fixed mark class.
    four=defaultdict(lambda:zeros(16))
    for (f,w),z in W.items():
        c,a,b=zip(*w)
        four[f,c][bits(a)][bits(b)]+=z
    for (f,c),a in four.items():
        if all(c<=c[i:]+c[:i] for i in C):test('wings',a)
    cube=defaultdict(lambda:zeros(16))
    for w,z in U.items():
        cube[w[:4]][bits(w[4:6]+w[8:10])][bits(w[6:8]+w[10:12])]+=z
    for tag in [0,8,12,6,14,15]:
        test('cube',cube[tuple((tag>>i)&1 for i in C)])
    # Combined site tests. Flags j,k are bit masks for forced vacancies.
    @cache
    def plane(s,j,k):
        a=zeros(8)
        for (f,w),z in W.items():
            if f and not s:continue
            if bits(w[1])&j or bits(w[3])&k:continue
            a[bits(w[0])][bits(w[2])]+=z
        return a
    for j,k in [(0,0),(7,0),(7,7)]:test('site',plane(0,j,k))
    for s,j in product(B,[0,1,2,3,6,7]):
        if s or j:test('plane',plane(s,j,j))
    # Actual 513 by 513 diagonal-plus-border Schur complement, with
    # no decimal rounding. Opposite-side symmetry reduces the cross block.
    arrow=[]
    for i,a,b in product(B,B,B):
        if b<a:continue
        d=Counter()
        r=Counter()
        other=0
        for (f,w),z in W.items():
            if w[0][1:]!=(a,b):continue
            c=w[0][0]
            if occ(f)==i:
                (d if i==c else r)[w[1:]]+=z
            elif c!=i:other+=z
        assert len(d)==512 and min(d.values())>shift and set(r)<=set(d)
        schur=other-shift-sum(r[v]**2/(d[v]-shift) for v in d)
        assert schur>0
        cnt['half']+=1
        arrow.append(float(schur/norm))
    assert (sum(cnt.values()),len(raw))==(305,298)
    print('Matrices PD even after subtracting 1e-20 I',dict(cnt))
    print('Non-arrow exact duplicates',sum(raw.values())-len(raw),'row-multiset classes',len(perms))
    print('Minimum rational Schur slack after shift (display)',min(arrow))
    # Stronger family not required in the note, all independent masks.
    ps=[positive(plane(s,j,k),shift) for s,j,k in product(B,range(8),range(8))]
    assert min(ps)>0
    print('All 128 site masks also PD, min shifted LDL pivot (display)',float(min(ps)/norm))
    assert positive([[1,2],[2,1]],Q(0))<0

def root_tests(data,spec):
    value,W,U,M,N,D,S,norm=data
    tlo,thi,dlo,dhi,factors=spec
    cnt=Counter()
    margins={}
    worst={}
    unit=10**24
    def compare(tag,i,j,coarse,source,out,ident):
        assert source>0
        z=0
        for a,r in factors(i,coarse):
            for b,s in factors(j,coarse):
                # Divide both sides by sqrt(source), then round each
                # radical down to 24 places and square the positive sum.
                h=r*s*out(a,b)*unit**2/source
                z+=isqrt(h.numerator//h.denominator)
        ratio=Q(z*z,unit**2)/(9*thi**4)
        assert ratio>1,(tag,ident,float(ratio))
        cnt[tag]+=1
        if ratio<margins.get(tag,10**30):margins[tag]=ratio;worst[tag]=ident
    for i,j,k in product(range(6),range(6),C):
        compare('parallel',i,j,False,M[i,j,0,0,k],lambda a,b:M[a,b,1,1,k],(i,j,k))
    for i,k in product(range(1,6),C):
        compare('legs',i,i,False,M[0,0,i,i,k],lambda a,b:M[1,1,a,b,k],(i,k))
    for i,j,g in product(I,I,comp(3,4)):
        compare('histogram',i,j,True,N[i,j,0,g],lambda a,b:N[a,b,1,g],(i,j,g))
    for (k,i),(l,j) in combinations_with_replacement(product(C,I),2):
        compare('paired',i,j,True,D[i,j,0,k,l],lambda a,b:D[a,b,1,k,l],(i,j,k,l))
    assert sum(cnt.values())==422
    print('Root tests',dict(cnt))
    for t,x in margins.items():print(t,'minimum lower squared ratio (display)',float(x),'at',worst[t])

def evaluate(row,x):
    assert all(0<=i<len(x) and type(w)==int for i,w in row.items())
    return sum(x[i]*w for i,w in row.items())
def check_rows(keys,rows,x):
    eq,ub,total=rows
    d=evaluate(total,x)
    assert d==x[keys['old','one']]>0
    assert all(evaluate(row,x)==0 for row in eq)
    vals=[evaluate(row,x) for row in ub]
    assert min(vals)>=0
    y=Q(x[keys['y',]],d)
    print('y =',y,'(display)',float(y),'q, Q',*[float(Q(x[keys['old',s]],d)) for s in ('q','Q')])
    print('zero coordinates',x.count(0),'zero inequality slacks',vals.count(0))
    return y

def dual_bound(keys,rows,z):
    eq,ub,total=rows
    scale,constant,weights=z
    assert type(scale)==type(constant)==int and scale>0
    assert len(set(map(int,weights)))==len(weights)
    # Form D*y minus the weighted certificate, grouping coefficients
    # by column. Lower-bound this remainder over the coordinate box.
    col=defaultdict(list)
    for j,w in total.items():col[j].append(-constant*w)
    col[keys['y',]].append(scale)
    for k,m in weights.items():
        i=int(k)
        assert 0<=i<len(eq)+len(ub) and type(m)==int
        if i<len(eq):r=eq[i]
        else:
            assert m>=0
            r=ub[i-len(eq)]
        for j,w in r.items():col[j].append(-m*w)
    resid=[sum(col[j]) for j in range(len(keys))]
    # The square block lies on a simplex with orbit multiplicities.
    error=min([Q(0)]+[Q(resid[j],u) for j,u in total.items()])
    for k,j in keys.items():
        if j not in total:
            cap=10000 if k[0]=='sl' else 1
            error+=min(0,resid[j])*cap
    print('Dual nonzero multipliers',sum(bool(x) for x in weights.values()),'residual charge (display)',float(-error/scale))
    return min(Q(1),(constant+error)/scale)

def main():
    keys=decode()
    strong=load('strong')
    point=load('point')
    data=tables(keys,strong)
    tables(keys,point)
    print('Independent orbit, vertex decompositions and marginal checks passed for both points.')
    spec=spectral()
    tlo,thi,dlo,dhi,_=spec
    root_tests(data,spec)
    matrices(data)
    # Use released generator only to obtain the ordered LP. Do not
    # import its verifier, full-matrix or numerical optimization scripts.
    sys.path.insert(0,str(ROOT/'src'))
    import extend
    k,e,b,c,m,n=extend.run(STEM)
    assert k==keys
    assert m==Counter(keys[sq(*p)] for p in product(Z,Z,Z,Z,C))
    assert (len(k),len(e),len(b))==(7586,2374,31358)
    print('LP ordered columns and rows',len(k),len(e),len(b))
    rows=e,b,m
    y=check_rows(k,rows,strong)
    assert Q('.401982896953')<y<Q('.401982896954')<72*tlo**6-Q('.00773')
    upper=check_rows(k,rows,point)
    lower=dual_bound(k,rows,load('dual'))
    assert Q('.31442634')<lower<upper<Q('.31443952')
    assert tlo+dlo*lower>Q('.47081245')
    assert lower>Q('.7674')*72*thi**6
    print('Lower y, u, share (display)',float(lower),float(tlo+dlo*lower),float(lower/(72*thi**6)))
    k,e,b,c,m,n=extend.emit()
    assert (len(k),len(e),len(b))==(3457,689,14080)
    assert k=={key:j for key,j in keys.items() if j<3457}
    loadjoint=lambda f:json.loads((ROOT/'joint'/(f+'.json')).read_text())
    lo=dual_bound(k,(e,b,m),loadjoint('dual'))
    hi=check_rows(k,(e,b,m),loadjoint('repaired'))
    assert Q('.30821998')<lo<hi<Q('.30823531')
    print('Previous Joint interval (display)',float(lo),float(hi))
    print('PASS')
if __name__=='__main__':main()
