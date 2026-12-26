"""Independent four-arm audit. Python 3.10+, standard library.
No arguments runs the reconstruction. --compare NEXT compares freshly generated
coefficients. --archive ARCHIVE checks its signed model interface as well.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from math import gcd, lcm, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import gzip
import importlib
import json
import subprocess
import sys

if not __debug__:
    raise SystemExit('Run with assertions enabled.')
sys.dont_write_bytecode=True

C=range(4)
DUAL=(0,2,1,3)
MASK=range(16)
DIR=((1,0),(0,1),(-1,0),(0,-1))
# Reflections interchanging the two transverse coordinates and reversing one.
TRANS=[tuple(DIR.index(p) for p in image) for image in
       [[(y,x) for x,y in DIR],[(-x,y) for x,y in DIR]]]


def orbit(seed,moves):
    out={seed}
    pending=[seed]
    while pending:
        for z in moves(pending.pop()):
            if z not in out:
                pending.append(z)
                out.add(z)
    return out


def partition(seeds,moves):
    seen=set()
    for x in seeds:
        if x in seen:
            continue
        bag=orbit(x,moves)
        assert x==min(bag) and bag.isdisjoint(seen)
        seen.update(bag)
        yield x,bag


def hist(values,n=4):
    out=[0]*n
    for v in values:
        out[v]+=1
    return tuple(out)


def atom(c,a,b):
    """Reduce three raw sector labels."""
    x,y=int(a!=0),int(b!=0)
    if c:
        tau=[7 if c==3 else 2,4,5][x+y]
    elif x+y==1:
        tau=6 if a+b==3 else 1
    else:
        tau=3 if x else 0
    return c,x,y,tau


ALPHABET=sorted({atom(*abc) for abc in product(C,repeat=3)})
TYPES=sorted({(c,tau) for c,x,y,tau in ALPHABET})


def perm(w,p):
    return tuple(w[i] for i in p)


def multiset_moves(w):
    yield tuple(sorted((DUAL[c],t) for c,t in w))


def word_moves(w):
    for p in TRANS:
        yield perm(w,p)
    # Reflection in x with cyclic orientation, and global conjugation.
    yield tuple((DUAL[c],y,x,tau) for c,x,y,tau in w)
    yield tuple((DUAL[c],x,y,tau) for c,x,y,tau in w)


def c_moves(c):
    for p in TRANS:
        yield perm(c,p)
    yield tuple(DUAL[i] for i in c)


def binary_moves(w):
    for p in TRANS:
        yield perm(w,p)
    yield tuple((e,b,a) for e,a,b in w)


def bits(w,k):
    return sum(2**i*z[k] for i,z in enumerate(w))


def matrix_index(w):
    return tuple(z[0] for z in w),bits(w,1),bits(w,2)


def burnside():
    # D4 cycle structures 1^4, 1^2 2, 2^2, 4.
    def fixed(n,t):
        return t**4+2*n*t**2+3*n*n+2*n
    assert len(ALPHABET)==18 and len(TYPES)==13
    assert sum(fixed(18,t) for t in (18,8,10,4))==32*4422
    assert sum(fixed(4,t) for t in (4,2))==16*34
    assert sum(fixed(8,t) for t in (8,4))==16*378
    assert 1820+210+3*28+6==2*1060
    print('Burnside counts checked for all four quotients.')


def geometry():
    for L in (4,6,8):
        def step(q,j,s=1):
            return tuple((x+(s if i==j else 0))%L for i,x in enumerate(q))
        def mirror(q,j):
            return tuple((1-x)%L if i==j else x for i,x in enumerate(q))
        def link(q,j,s):
            return (q if s==1 else step(q,j,-1),j)
        def neighbors(q):
            return {step(q,j,s) for j in (1,2) for s in (-1,1)}
        for j in (0,3):
            endpoints=Counter()
            for q in product(range(L),repeat=4):
                r=step(q,j)
                if mirror(q,j)==r:
                    endpoints.update([q,r])
                    assert q[j] in (0,L//2)
                    for u in range(4):
                        if u!=j:
                            assert mirror(step(q,u),j)==step(r,u)
            assert len(endpoints)==4*L**3 and max(endpoints.values())==1
        o=(0,0,0,0)
        e=(o,0)
        star={e}
        for u,s in product((1,2),(-1,1)):
            r=step(o,u,s)
            a,b=link(o,u,s),link(step(o,0),u,s)
            assert (mirror(a[0],0),a[1])==b
            star.update(((r,0),a,b))
            assert mirror(r,0)==step(r,0)
            pair={e,(r,0),a,b}
            pair.update((q,0) for q in neighbors(o)|neighbors(r))
            assert len(pair)==10
            swap=lambda q:(q[3],q[1],q[2],q[0])
            assert swap(r)==r and swap(step(r,0))==step(r,3)
            assert {swap(a[0]),swap(b[0])}=={a[0],step(a[0],3)}
        assert len(star)==13
        print(f'L={L}: disjoint seams, four arm pairs reflected, 13 star links and 10 J links distinct.')


def signed_kernels():
    # Monomial SU(3) matrices with fourth roots of unity. All integer-complex
    # entries and sums are exactly representable at these sizes.
    def mono(p,z):
        eps=(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
        phases=(z,z,eps*z**2)
        assert eps*prod(phases)==1
        return tuple(phases[i] if p[i]==j else 0 for i,j in product(range(3),repeat=2))
    group=[mono(p,z) for z in (1,1j) for p in permutations(range(3))]
    def dot(x,y):
        return sum(a*b.conjugate() for a,b in zip(x,y))
    z=[i-3+1j*(i%5-2) for i in range(len(group))]
    for dual in (False,True):
        def feature(g,h):
            return tuple(a*(b.conjugate() if dual else b) for a in g for b in h)
        features=[feature(g,group[(i*5+3)%len(group)]) for i,g in enumerate(group)]
        mat=[[dot(x,y) for y in features] for x in features]
        assert any(q.imag!=0 for row in mat for q in row)
        for i,j in product(range(len(group)),repeat=2):
            x=dot(group[i],group[j])
            y=dot(group[(i*5+3)%len(group)],group[(j*5+3)%len(group)])
            assert mat[i][j]==x*(y.conjugate() if dual else y)
            assert mat[i][j]==mat[j][i].conjugate()
        quad=sum(a.conjugate()*b*val for a,row in zip(z,mat) for b,val in zip(z,row))
        vec=[sum(a.conjugate()*b for a,b in zip(z,col)) for col in zip(*features)]
        assert quad==dot(vec,vec) and quad.real>=0
    print('Complex kernel checks passed for equal and opposite signed crossings.')


def primitive(mapping):
    nonzero={j:Q(v) for j,v in mapping.items() if v}
    den=lcm(*(v.denominator for v in nonzero.values()))
    nums={j:int(v*den) for j,v in nonzero.items()}
    g=gcd(*nums.values()) or 1
    return tuple(sorted((j,v//g) for j,v in nums.items()))


def walsh(a,m):
    return 1 if (a&m).bit_count()%2==0 else -1


def form(M,c,v):
    row=Counter()
    for a,b in product(MASK,repeat=2):
        if v[a]*v[b]:
            for j,p in M[c,a,b].items():
                row[j]+=p*v[a]*v[b]
    return primitive(row)


def project(bag,positional,binary):
    d=Counter()
    for w in bag:
        ct=[(v[0],v[-1]) for v in w]
        d['cnt',hist((t for c,t in ct),8)]+=1
        d['hist',hist(c for c,t in ct)]+=1
        if positional:
            b=tuple((int(c!=0),x,y) for c,x,y,t in w)
            d['wing',binary[b]]+=1
        for j in range(4):
            others=[w[(j+k)%4] for k in (1,2,3)]
            g=hist(p[0] for p in others)
            d['4near',(*ct[j],g)]+=1
            if positional:
                u=tuple(int(p[0]!=0) for p in others)
                flag=int(sum(v[1]+v[2] for v in others)==0)
                d['4side',(w[j],g,u,flag)]+=1
    return tuple((name,key,n,len(bag)) for (name,key),n in sorted(d.items()))


def compact_cuts(bags):
    # Recover the parity independently from the raw wing configurations.
    possible=defaultdict(set)
    for c,a,b,t in ALPHABET:
        possible[c,t].add(a^b)
    assert all(len(s)==1 for s in possible.values())
    d=defaultdict(Counter)
    for j,(_,bag) in enumerate(bags):
        for w in bag:
            h=hist(c for c,t in w)
            parity=0
            for r in w:
                if 1 in possible[r]:
                    parity^=1<<r[0]
            for mask in range(1,16):
                d[h,mask][j]+=Q(walsh(parity,mask),len(bag))
    return sorted({primitive(row) for row in d.values() if min(row.values())<0})


def reconstruct():
    bins={w:r for r,bag in partition(product(product((0,1),repeat=3),repeat=4),binary_moves) for w in bag}
    assert len(bins)==4096 and len(set(bins.values()))==378
    compact=list(partition(combinations_with_replacement(TYPES,4),multiset_moves))
    position=list(partition(product(ALPHABET,repeat=4),word_moves))
    assert len(compact)==1060 and sum(len(b) for _,b in compact)==1820
    assert len(position)==4422 and sum(len(b) for _,b in position)==18**4
    assert set().union(*(s for x,s in position))==set(product(ALPHABET,repeat=4))
    c_orbits=dict(partition(product(C,repeat=4),c_moves))
    assert len(c_orbits)==34 and sum(map(len,c_orbits.values()))==256
    assert (1,1,1,2) not in c_orbits[1,1,1,1]
    assert (2,2,2,2) in c_orbits[1,1,1,1]
    columns={}
    for model,bags in [('compact',compact),('position',position)]:
        columns[model]=[(r,len(bag),project(bag,model=='position',bins)) for r,bag in bags]
        lengths=Counter()
        for _,_,p in columns[model]:
            lengths.update(category for category,*_ in p)
        print(model,'column count',len(bags),'orbit sizes',dict(sorted(Counter(len(s) for r,s in bags).items())),
              'projection nonzeros',dict(lengths))
    # Accumulate all 256 labeled matrices before taking any quotient.
    M=defaultdict(dict)
    for j,(r,bag) in enumerate(position):
        counts=Counter(matrix_index(w) for w in bag)
        assert sum(counts.values())==len(bag)
        for key,m in counts.items():
            M[key][j]=Q(m,len(bag))
    assert len(M)==256*16*16
    changes={(x,p):sum(((x>>k)&1)<<i for i,k in enumerate(p)) for p in TRANS for x in MASK}
    for (c,a,b),row in M.items():
        assert row==M[c,b,a]==M[tuple(DUAL[k] for k in c),a,b]
        for p in TRANS:
            assert row==M[perm(c,p),changes[a,p],changes[b,p]]
    mass=Counter()
    for c,orb in c_orbits.items():
        for a,b in product(MASK,repeat=2):
            for j,z in M[c,a,b].items():
                mass[j]+=z*len(orb)
    assert set(mass)==set(range(len(position))) and set(mass.values())=={1}
    print('Validated 65,536 ordered matrix cells, including all 8,704 representative cells.')
    cuts={'compact':compact_cuts(compact)}
    pos={form(M,c,[walsh(i,k) for i in MASK]) for c in c_orbits for k in range(1,16)}
    cuts['position']=sorted(row for row in pos if any(v<0 for _,v in row))
    assert (len(cuts['compact']),len(cuts['position']))==(91,344)
    print('Verified 91 compact and 344 positional primitive signed rows.')
    return columns,M,c_orbits,cuts


def flip_hist(h):
    return tuple(h[k] for k in DUAL)


def j_moves(y):
    e,c,a,b,g,h=y
    # The physical x and transverse mirrors, and global conjugation.
    for r,s,t,u,k,l in [(e,c,b,a,g,h),(c,e,a,b,h,g),(e,c,a,b,g,h)]:
        yield DUAL[r],DUAL[s],DUAL[t],DUAL[u],flip_hist(k),flip_hist(l)


def verify_bridge(original,directory,columns,cuts,archive):
    sys.path.insert(0,str(original))
    bridge=importlib.import_module('bridge')
    assert Path(bridge.__file__).resolve()==original/'bridge.py'
    hists=sorted({hist(xs) for xs in product(C,repeat=3)})
    jmap={v:('J',u) for u,orb in partition(product(C,C,C,C,hists,hists),j_moves) for v in orb}
    assert len(jmap)==102400 and len(set(jmap.values()))==16424
    assert all(bridge.jkey(*a)==rep for a,rep in jmap.items())
    names=set(jmap.values())
    for _,_,rows in columns['position']:
        for t,x,n,d in rows:
            if t in ('cnt','hist','wing'):
                names.add((t,0,x) if t in ('hist','wing') else (t,x))
    if archive is None:
        keys={k:i for i,k in enumerate(sorted(names,reverse=True))}
    else:
        sys.path.insert(0,str(archive/'src'))
        law=importlib.import_module('law')
        assert Path(law.__file__).resolve()==archive/'src'/'law.py'
        directions=json.loads((archive/'results'/'directions.json').read_text())
        keys,eq,ub,cost,total,tags=law.build('RJ7xVDCU',extra=directions)
        assert (len(keys),len(eq),len(ub))==(39934,11442,43620)
        assert names=={k for k in keys if k[0] in ('J','cnt') or (k[0] in ('hist','wing') and k[1]==0)}
        assert all(law.state('J',*a)==rep for a,rep in jmap.items())
        binary={w for tag,_,w in (k for k in names if k[0]=='wing')}
        assert len(binary)==378 and set(law.wingorbits())==binary
        assert all(set(law.wings(w))==orbit(w,binary_moves) for w in binary)
        print('Archive: 39,934 keys, 102,400 ordered J atoms, 378 W orbits, 330 counts, 35 histograms verified.')
    old=defaultdict(Counter)
    direct=[Counter(),Counter()]
    for key in names:
        j=keys[key]
        t,x=key[0],key[-1]
        if t=='J':
            continue
        old[t,x][j]-=1
        if t=='cnt':
            for r,i in enumerate((7,2)):
                if x[i]==1:
                    direct[r][j]+=1
    # Every J atom already sums over assignments inside each histogram.
    for (e,c,a,b,g,h),rep in jmap.items():
        if e==0:
            t=atom(c,a,b)[-1]
            old['4near',(c,t,g)][keys[rep]]-=4
            if t==7 and g[3]==0:
                direct[0][keys[rep]]-=4
            if t==2 and g[1]+g[2]==0:
                direct[1][keys[rep]]-=4
    assert [dict(row) for row in direct]==bridge.direct(keys)
    if archive is not None:
        point=json.loads((archive/'results'/'point.json').read_text())
        dot=lambda row:sum(point[j]*x for j,x in row.items())
        assert len(point)==len(keys) and min(point)>=0
        assert all(dot(row)==0 for row in eq) and min(dot(row) for row in ub)>=0
        slacks=[dot(row) for row in direct]
        assert slacks[0]<0<slacks[1]
        print('Archived integer point satisfies the old equalities and inequalities.')
        print('New inclusion numerators',slacks,'common denominator',dot(total))
        print('Normalized slacks',*[n/dot(total) for n in slacks])
    for model,wing_count in [('compact',0),('position',0),('position',378)]:
        wing=(lambda w:keys['wing',0,w]) if wing_count else None
        new,eq,cut=bridge.extension(keys,directory,model,wing)
        assert new==[(model,k) for k,_,_ in columns[model]]
        target={key:row.copy() for key,row in old.items() if wing_count or key[0]!='wing'}
        for j,(_,_,rows) in enumerate(columns[model],len(keys)):
            for t,x,n,d in rows:
                if (t,x) in target:
                    target[t,x][j]+=Q(n,d)
        assert len(eq)==len(target)==625+wing_count
        assert [dict(primitive(target[k])) for k in sorted(target)]==eq
        assert [{j+len(keys):v for j,v in row} for row in cuts[model]]==cut
        print(f'Bridge {model}: {len(eq)} equations and {len(cut)} inequalities match symbolically.')


def freeze(x):
    return tuple(map(freeze,x)) if type(x)==list else x


def load_rows(directory,stem):
    with gzip.open(directory/(stem+'.jsonl.gz'),'rt') as f:
        return [freeze(json.loads(s)) for s in f]


def compare(directory,columns,M,c_orbits,cuts):
    for model in columns:
        assert load_rows(directory,model)==columns[model]
        assert load_rows(directory,model+'_signs')==cuts[model]
    direct=[]
    for c in sorted(c_orbits):
        data=tuple((a,b,tuple((j,v.numerator,v.denominator) for j,v in sorted(M[c,a,b].items())))
                   for a in MASK for b in range(a,16))
        direct.append((c,data))
    assert load_rows(directory,'leg_matrices')==direct
    print('All exported projection, matrix and signed-row coefficients match the reconstruction.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--compare',type=Path,help='directory containing wing.py, blocks.py and bridge.py')
    p.add_argument('--sparse',type=Path,help='optional folder of pre-existing JSONL exports')
    p.add_argument('--archive',type=Path,help='directory containing src/law.py and results (requires --compare)')
    args=p.parse_args()
    if args.archive and not args.compare:
        p.error('--archive requires --compare')
    burnside()
    geometry()
    signed_kernels()
    model=reconstruct()
    if args.sparse:
        compare(args.sparse,*model)
    if args.compare:
        old=args.compare.resolve()
        with TemporaryDirectory(dir=Path(__file__).resolve().parent) as tmp:
            folder=Path(tmp)/'regen'
            for exe,params in [('wing',['--export',folder]),('blocks',[folder,'--export'])]:
                subprocess.run([sys.executable,'-B',old/(exe+'.py'),*params],check=True,stdout=subprocess.PIPE)
            compare(folder,*model)
            verify_bridge(old,folder,model[0],model[3],args.archive.resolve() if args.archive else None)
    print('All requested checks passed.')
