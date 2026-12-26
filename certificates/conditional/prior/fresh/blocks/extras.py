"""Optional exact linear rows in the archive conventions. See review.md.

The keys argument is the original dictionary, before appending position
variables. Column j of audit.reconstruct()[0]['position'] lives at len(keys)+j.
No row is scaled by an implicit factor depending on an archived point.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path
import json
import sys
from audit import C,DUAL,MASK,atom,form,hist,j_moves,orbit,primitive,walsh,word_moves


def u_moves(y):
    e,c,a,b,(u,d),(v,f)=y
    yield c,e,a,b,(v,f),(u,d)
    yield e,c,b,a,(u,d),(v,f)
    yield e,c,a,b,(u[::-1],d),(v[::-1],f)
    yield DUAL[e],DUAL[c],DUAL[a],DUAL[b],(u,d),(v,f)


def u_equations(keys,position):
    """Wire the stored 4side letters to U. Each output row equals zero."""
    rows=defaultdict(Counter)
    for j,(_,_,terms) in enumerate(position,len(keys)):
        for t,x,r,n in terms:
            if t=='4side':
                letter,g,u,d=x
                rows[letter,u,d][j]+=Q(r,n)
    ext=list(product(product((0,1),repeat=3),(0,1)))
    for c,a,b,U,V in product(C,C,C,ext,ext):
        key=('U',min(orbit((0,c,a,b,U,V),u_moves)))
        rows[atom(c,a,b),*U][keys[key]]-=4
    assert len(rows)==18*8*2
    assert all(min(r.values())<0<max(r.values()) for r in rows.values())
    return sorted({primitive(row) for row in rows.values()})


def pair_cuts(M,reps):
    """34 extra directions. Rows act on the positional columns alone."""
    v=[1]+[0]*14+[-1]
    return sorted({form(M,c,v) for c in reps})


def split_cuts(position,reps):
    """Signs for the available F/H split at a sole occupied leg.
    For each i with c_i=0, the endpoint function is +1 for F and -1 for H
    when leg i is active. When leg i is vacant use the negative of a Walsh
    character of the other three legs. Both active gives an upper bound +1.
    Each returned row acts on the positional columns alone and must be >=0.
    """
    rows=defaultdict(Counter)
    for j,(seed,n,_) in enumerate(position):
        for w in orbit(seed,word_moves):
            c=tuple(z[0] for z in w)
            if c not in reps or 0 not in c:
                continue
            for i,(s,a,b,t) in enumerate(w):
                if s!=0:
                    continue
                for k in range(1,16):
                    if k&(1<<i):
                        continue
                    def endpoint(active,r):
                        if active:
                            return 1 if t==1 else -1
                        return -walsh(sum(z[r]<<l for l,z in enumerate(w)),k)
                    val=1 if a*b else endpoint(a,1)*endpoint(b,2)
                    rows[c,i,k][j]+=Q(val,n)
    return sorted({primitive(row) for row in rows.values() if min(row.values())<0})


def j_blocks(keys):
    """Return p,S,O rows at e=c=0 for each ORDERED pair of exterior histograms."""
    H=sorted({hist(x) for x in product(C,repeat=3)})
    blocks={}
    for g,h in product(H,repeat=2):
        rows=[Counter(),Counter(),Counter()]
        for a,b in product(C,repeat=2):
            if b and not a:
                continue  # S is one specified orientation.
            label=('J',min(orbit((0,0,a,b,g,h),j_moves)))
            rows[int(a!=0)+int(b!=0)][keys[label]]+=1
        assert [sum(r.values()) for r in rows]==[1,3,9]
        blocks[g,h]=rows
    return blocks


def weighted_cube(blocks,k):
    """Return the rational lower bound on D. Do not clear denominators
    until this row has been embedded into the desired trial inequality.
    """
    out=Counter()
    for gh,(_,S,O) in blocks.items():
        weight=Q(k[gh])
        assert 0<=weight<1
        for j,v in S.items():
            out[j]+=v*weight
        for j,v in O.items():
            out[j]-=v*weight**2/(4*(1-weight))
    return {j:v for j,v in out.items() if v}


def best_grid(s,o,N=100):
    """Integer data, nearest optimal grid point by exact comparisons."""
    assert s>=0 and o>=0 and N>0
    if s==0:
        return Q(0)
    if o==0:
        return Q(N-1,N)
    m=N-isqrt((N*N*o)//(4*s+o))
    options=[Q(i,N) for i in (m-1,m) if 0<=i<N]
    return max(options,key=lambda k:k*s-k*k*o/(4*(1-k)))


def dot(row,vec):
    return sum(v*vec[j] for j,v in row.items())


def archive_test(root,columns):
    sys.path.insert(0,str(root/'src'))
    import law
    read=lambda filename:json.loads((root/'results'/(filename+'.json')).read_text())
    keys,_,_,_,total,_=law.build('RJ7xVDCU',extra=read('directions'))
    raw=read('point')
    den=dot(total,raw)
    blocks=j_blocks(keys)
    assert len(blocks)==400
    data={gh:[dot(r,raw) for r in rows] for gh,rows in blocks.items()}
    p,s,o=map(sum,zip(*data.values()))
    grid=100
    ks={gh:best_grid(v[1],v[2],grid) for gh,v in data.items()}
    fixed=best_grid(s,o,grid)
    bound=weighted_cube(blocks,ks)
    val=dot(bound,raw)
    base=dot(weighted_cube(blocks,dict.fromkeys(blocks,fixed)),raw)
    assert base==fixed*s-fixed**2*o/(4*(1-fixed)) and val>=base
    assert val==sum(ks[gh]*S-ks[gh]**2*O/(4*(1-ks[gh])) for gh,(_,S,O) in data.items())
    print('Archive J diagnostics with grid step 1/100. Aggregate p, S, O:',*[z/den for z in (p,s,o)])
    print('D lower tests evaluated at the old point: common weight',float(base/den),'separate weights',float(val/den))
    print('Conditional minus common (exact)',(val-base)/den)
    failures=sum(s*s>p*o for p,s,o in data.values())
    print('Ordered J groups violating the required 2 by 2 binary minor:',failures)
    print('These diagnostics do not establish a new optimum.')
    # A nonuniform product distribution with charge symmetry. The three
    # independent exterior legs on either side are unaffected by L=4.
    weights=(2,3,3,5)
    n=sum(weights)
    q=Q(weights[0],n)
    vec=[Q(0)]*(len(keys)+len(columns))
    ext=list(product(product((0,1),repeat=3),(0,1)))
    def exterior(u,d):
        return q**(3-sum(u))*(1-q)**sum(u)*(q**6 if d else 1-q**6)
    for e,c,a,b,U,V in product(C,C,C,C,ext,ext):
        args=(e,c,a,b,U,V)
        label=('U',min(orbit(args,u_moves)))
        assert label==law.state('U',*args)
        j=keys[label]
        mass=Q(weights[e]*weights[c]*weights[a]*weights[b],n**4)*exterior(*U)*exterior(*V)
        assert vec[j] in (0,mass)
        vec[j]=mass
    prior=Counter()
    for c,a,b in product(C,repeat=3):
        prior[atom(c,a,b)]+=Q(weights[c]*weights[a]*weights[b],n**3)
    for j,(w,m,_) in enumerate(columns,len(keys)):
        mass=q*m
        for z in w:
            mass*=prior[z]
        vec[j]=mass
    assert sum(vec[len(keys):])==q
    rows=u_equations(keys,columns)
    assert all(dot(dict(row),vec)==0 for row in rows)
    vec[-1]+=1
    assert any(dot(dict(row),vec) for row in rows)
    print('U adapter:',len(rows),'distinct rows from 288 ordered cells. Nonuniform product and corruption checks passed.')


if __name__=='__main__':
    from audit import reconstruct
    columns,M,reps,cuts=reconstruct()
    print('Extra PSD pair rows',len(pair_cuts(M,reps)),'and split rows',len(split_cuts(columns['position'],reps)))
    if len(sys.argv)>1:
        archive_test(Path(sys.argv[1]).resolve(),columns['position'])
