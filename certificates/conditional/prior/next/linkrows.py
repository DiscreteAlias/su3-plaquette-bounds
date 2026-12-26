"""Cuts from the cube in the ordered (e,c,a,b,k) square law at six.
The input mu(e,c,a,b,k) returns an LP index, per ordered state, never a total
orbit mass. The optional synthetic compression tests use only the orbit rule.
"""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from blocks import primitive

L=F('0.102430320502')
U=F('0.102430320503')
R=F('0.363408767955')
def masses(mu):
    p,S,O,f,Q,G=[Counter() for _ in range(6)]
    for e,c,a,b in product(range(7),repeat=4):
        for k in range(4):
            j=mu(e,c,a,b,k)
            if e==c==a==b==0:p[j]+=1
            if not (e or c or a) and b:S[j]+=1
            if not (e or c) and a and b:O[j]+=1
            if e==c==a==b and e in (1,2):f[j]+=1
            if e in (1,2):Q[j]+=1
            if not e and c==a==b and c in (1,2):G[j]+=1
    return p,S,O,f,Q,G
def linear(*terms):
    d=Counter()
    for w,v in terms:
        for j,a in v.items():d[j]+=w*a
    return d

def rows(mu):
    p,S,O,f,Q,G=masses(mu)
    lower=[Counter()]
    for z in ('0.25','0.5','0.625','0.70','0.736','0.75','0.8','0.875','0.92','0.97'):
        a=F(z)
        lower.append(linear((a,S),(-a*a/(4*(1-a)),O)))
    for a,b in [('1.22','1.49'),('1.19','1.65'),('1.1','1.5'),('1.1','2'),('1.3','1.9')]:
        u,v=F(a),F(b)
        lower.append(linear(((2-u-1/u)/(v-u),p),((2-1/u-1/v)/(v-u),S),
                            (-1/(v*(v-u)),O)))
    for s in ('1','1.03','1.056','1.09','1.15','1.25','1.4'):
        d=F(s)
        for e in lower:
            gain=linear((L*(2*d-d*d),p),(2*L*d*R,e))
            yield dict(primitive(linear((1,f),(-1,gain))))
            yield dict(primitive(linear((1,Q),(-4,gain),(F(2,3)*U*d*d,G))))

def synthetic():
    import cube
    assert L<cube.wl<cube.wh<U and 0<R<cube.rl
    bar=(0,2,1,4,3,5,6)
    keys={}
    def mu(e,c,a,b,k):
        t=min((m[e],m[c],m[i],m[j],k) for i,j in ((a,b),(b,a)) for m in (bar,range(7)))
        return keys.setdefault(t,len(keys))
    M=masses(mu)
    assert len(keys)==2888
    assert [sum(row.values()) for row in M]==[4,24,144,8,2744,8]
    cuts=list(rows(mu))
    assert len(cuts)==224 and len(set(tuple(sorted(r.items())) for r in cuts))==224
    # High occupation of both coherent signs with all k=0, and a small vacant part.
    def value(r):
        return r.get(mu(0,0,0,0,0),0)+r.get(mu(1,1,1,1,0),0)
    assert all(value(r)>0 for r in cuts)
    assert all(r.get(mu(0,0,0,0,0),0)<0 for r in cuts[:2])
    print(len(cuts),'cube-derived integer rows on',len(keys),'synthetic square columns.')
    print('Both unboosted tests exclude the all-empty control. Coefficient enclosures checked.')
if __name__=='__main__':synthetic()
