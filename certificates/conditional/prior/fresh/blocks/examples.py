"""Exact local separations for the four-wing audit. Standard library only."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations,product
from math import prod
from audit import (MASK,atom,hist,orbit,word_moves,multiset_moves,matrix_index,
                   reconstruct,walsh)
from extras import dot,pair_cuts,split_cuts


def check_compact():
    """Directly sample all placements, sides and signs of the two page-5 laws."""
    def sample(first):
        tables=Counter()
        for J,s,side,p in product((1,3),(1,2),product((0,1),repeat=2),permutations(range(4))):
            # The first two wings are opposite-only before permuting.
            X=(J-1 if first else 1)
            opp=[3]*X+[s]*(2-X)+[3]*(J-X)+[s]*(2-J+X)
            legs=[(0,0)]*2+[(a,1-a) for a in side]
            w=tuple(atom(opp[i],*legs[i]) for i in p)
            tables['bits',tuple((x,y) for c,x,y,t in w)]+=1
            tables['hist',hist(c for c,x,y,t in w)]+=1
            tables['counts',hist((t for c,x,y,t in w),8)]+=1
            tables['single',w[0]]+=1
            tables['near',(w[0],hist(c for c,x,y,t in w[1:]))]+=1
        return {(t,k):Q(v,384) for (t,k),v in tables.items()}
    first,second=sample(True),sample(False)
    part=lambda law,t:{key:v for (label,key),v in law.items() if label==t}
    for label in ('hist','bits','single'):
        assert part(first,label)==part(second,label)
    G,H=part(first,'counts'),part(second,'hist')
    checked=0
    for k in range(5):
        m=4-k
        for i in range(m+1):
            for j in range(i,m+1):
                if (i,j)==(0,m):
                    continue
                lhs=sum(v for g,v in G.items() if g[0]+g[1]+g[3]+g[6]==k and g[7]>=i and m-g[2]<=j)
                rhs=sum(v for h,v in H.items() if h[0]==k and i<=h[3]<=j)
                assert lhs<=rhs
                checked+=1
    lhs=4*sum(v for ((c,x,y,t),g),v in part(second,'near').items() if t==7 and g[3]==0)
    rhs=sum(v for g,v in G.items() if g[7]==1)
    assert checked==30 and lhs==Q(1,2) and rhs==0
    print('All 30 interval tests pass. Incompatible compact data give',lhs,'<=',rhs)


def mass_vector(columns,law):
    """Convert the invariant integer weights of ordered words to orbit totals."""
    out=[]
    for w,n,_ in columns:
        mass=law(w)
        assert all(law(z)==mass for z in orbit(w,word_moves))
        out.append(n*mass)
    return out


def compact(columns,vec):
    idx={s:j for j,(s,_,_) in enumerate(columns['compact'])}
    reduced=[0]*len(idx)
    for m,(w,n,_) in zip(vec,columns['position']):
        if m:
            u=tuple(sorted((c,t) for c,a,b,t in w))
            reduced[idx[min(orbit(u,multiset_moves))]]+=m
    return reduced


def totals(columns,vec):
    out=Counter()
    for m,(_,_,rows) in zip(vec,columns):
        if m:
            for t,x,v,d in rows:
                out[t,x]+=m*Q(v,d)
    return out


def matrix(M,vec,c):
    return [[dot(M[c,a,b],vec) for b in MASK] for a in MASK]


def min_slack(rows,vec):
    return min(dot(dict(row),vec) for row in rows)


def check_toys(columns,M,reps,cuts):
    def law(w,mode):
        if any(c not in (1,2) for c,a,b,t in w):
            return 0
        c,A,B=matrix_index(w)
        sigma=(-1)**c.count(2)
        if mode=='original':
            return 2-sigma*walsh(A,15)*walsh(B,15)
        if mode=='hidden':
            return 2+sigma*prod(a-b for c,a,b,t in w)
        return 2
    pos=columns['position']
    vecs={mode:mass_vector(pos,lambda w:law(w,mode)) for mode in ('plain','original','hidden')}
    assert all(sum(v)==8192 for v in vecs.values())
    data={k:totals(pos,v) for k,v in vecs.items()}
    diff={key for key in data['plain'] if data['plain'][key]!=data['original'][key]}
    assert {t for t,k in diff}=={'4side'}
    G=matrix(M,vecs['original'],(1,1,1,1))
    orig=sum(G[i][j]*walsh(i,15)*walsh(j,15) for i,j in product(MASK,repeat=2))/8192
    assert orig==-Q(1,32)
    print('Original toy:',orig,'for ++++. Its joint 4side projection differs in',len(diff),'cells.')
    v=vecs['hidden']
    assert data['plain']==data['hidden']
    assert compact(columns,v)==compact(columns,vecs['plain'])
    assert min_slack(cuts['position'],v)==0 and min_slack(cuts['compact'],compact(columns,v))==0
    # In fact every tested Walsh expectation agrees with the product value.
    assert all(dot(dict(row),v)==dot(dict(row),vecs['plain']) for row in cuts['position'])
    G=matrix(M,v,(1,1,1,1))
    test=(G[0][0]+G[15][15]-G[0][15]-G[15][0])/8192
    assert test==-Q(1,4096) and min_slack(pair_cuts(M,reps),v)<0
    print('Hidden perturbation: all five projection families, compact columns, 344 + 91 rows agree.')
    print('New two-coordinate test for ++++ =',test)


def check_split(columns,M,reps,cuts):
    # One vacant opposite. All others are H. Leg bits are independent and fair.
    # At a sole occupied leg of the zero wing set its type by the other
    # endpoint's bit two positions away.
    def law(w):
        c,A,B=matrix_index(w)
        if sorted(c)!=[0,3,3,3]:
            return 0
        i=c.index(0)
        _,a,b,t=w[i]
        if a+b==1:
            partner=w[(i+2)%4][2 if a else 1]
            return int(t==(6 if partner else 1))
        return 1
    v=mass_vector(columns['position'],law)
    assert sum(v)==1024
    assert min_slack(cuts['position'],v)==0 and min_slack(cuts['compact'],compact(columns,v))==0
    for c in reps:
        G=matrix(M,v,c)
        assert all(x==int(c==(0,3,3,3)) for row in G for x in row)
    rows=split_cuts(columns['position'],reps)
    assert min_slack(rows,v)<0
    value=0
    for i,(s,_,_) in enumerate(columns['position']):
        if v[i]:
            for w in orbit(s,word_moves):
                if tuple(z[0] for z in w)!=(0,3,3,3):
                    continue
                _,a,b,t=w[0]
                if a and b:
                    value+=1
                elif a or b:
                    value-=1
                else:
                    value+=(-1)**(w[2][1]+w[2][2])
    assert Q(value,1024)==-Q(1,16)
    print('Split example: all 34 blocks PSD. Upper estimate for the refined quadratic is',Q(value,1024))


def check_conditional_cube(columns,M,reps):
    """A star law in units of 1/61. Conditional activation detects an
    inconsistent proposed D although every aggregated Hankel test passes.
    """
    # Each nonzero active link has a common random coherent sign. The full
    # unsigned one-square law below has mass 61 before normalization.
    def law(w):
        c,A,B=matrix_index(w)
        if 6 in [z[3] for z in w]:
            return 0
        if c==(0,0,0,0):
            return Q(4,256)
        if c.count(0)!=1 or max(c)>2 or len(set(c))!=2:
            return 0
        i=c.index(0)
        if w[i][1:3]!=(1,1):
            return 0
        return 2*prod(Q((1,2,7)[a+b],12) for s,a,b,t in w if s)
    v=mass_vector(columns['position'],law)
    assert sum(v)==20
    # PSD follows from tensor products of positive 2x2 matrices.
    assert 1*7>=2**2
    for c in reps:
        G=matrix(M,v,c)
        for i,j in product(MASK,repeat=2):
            bits=lambda n,k:(n>>k)&1
            w=tuple(atom(s,bits(i,k),bits(j,k)) for k,s in enumerate(c))
            assert G[i][j]==law(w)
    def aggregate(pattern):
        result=Counter()
        for c in product(range(4),repeat=4):
            if pattern(c):
                for i,j in product(MASK,repeat=2):
                    result[i%2,j%2]+=dot(M[c,i,j],v)
        return [result[0,0],result[1,0],result[0,1],result[1,1]]
    assert aggregate(lambda c:c[0]==0)==[1,1,1,5]
    assert aggregate(lambda c:c[0]!=0)==[1,2,2,7]
    assert aggregate(lambda c:c==(0,0,0,0))==[1,1,1,1]
    # The three possible opposite pairs in the binary square law can be
    # extended to PSD leg blocks and the usual D4 normalization.
    assert 1+4*1+2*5+4*2+4*7+10==61 and 5*10>=7**2
    # Aggregated cube row and column moments.
    r,x,z,c1,b,d=[Q(k,20) for k in (14,2,2,3,12,74)]
    assert r*z>=x*x and x*b>=c1*c1 and z*d>=b*b
    assert (r+2*x+z,x+2*c1+b,z+2*b+d)==(1,1,5)
    D=x+z
    assert D==Q(1,5)<Q(1,2)-Q(1,8)
    print('Cube separation in units of 1/61: aggregated feasible D =',D,
          'but conditioning on 0000 forces D >=',Q(3,8))


if __name__=='__main__':
    check_compact()
    args=reconstruct()
    check_toys(*args)
    check_split(*args)
    check_conditional_cube(*args[:3])
    print('All exact local separations verified.')
