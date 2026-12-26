"""A direct check on uncompressed ordered atoms of an integer assignment.
This path does not call state(), bridge(), near(), shared(), or the row builder.
"""
from collections import Counter,defaultdict
from fractions import Fraction
from itertools import product,permutations
from math import factorial
def audit(columns,x,n):
    V=range(4);Q=range(7);b=range(2)
    twin=[0,2,1,4,3,5,6]
    def ensure(p,message):
        if not p:raise ArithmeticError(message)
    def group(a):return min(a,3)
    def typ(a):return 0 if not a else 1 if a<3 else 2
    def flag(a):return int(bool(a))
    # Populate ordered events using the spatial generators, using a set
    # at each orbit solely to remove stabilizer repetitions.
    tables={key:{} for key in ('X','J','R','U','seven','mu','near','bridge','shared')}
    wm=Counter()
    def put(label,key,mass):
        vals=tables[label]
        ensure(key not in vals or vals[key]==mass,('orbit',label,key))
        vals[key]=mass
    for k,j in columns.items():
        tag=k[0];t=x[j]
        if tag=='wing':
            _,part,w=k
            variants=set()
            for flip,swap,i in product(b,b,V):
                r=w[::-1] if flip else w
                r=r[i:]+r[:i]
                if swap:r=tuple((e,d,c)for e,c,d in r)
                variants.add(r)
            for a in variants:
                u=tuple(e for e,p,q in a[1:])
                s=int(not any(p or q for e,p,q in a[1:]))
                wm[part,*a[0],u,s]+=Fraction(t,len(variants))
        elif len(k)==5 and type(tag)==int:
            e,c,a,d,h=k
            for swap,r in product(b,(Q,twin)):
                p,q=(a,d) if not swap else (d,a)
                put('mu',(r[e],r[c],r[p],r[q],h),t)
        elif tag in ('near','bridge'):
            dual=(0,2,1,3,4)
            e,c,i,*spec=k[1]
            for f in b:
                a,d,p=(dual[e],dual[c],dual[i])if f else(e,c,i)
                if tag=='near':
                    (g,)=spec
                    put(tag,(a,d,p,(g[0],g[2],g[1],g[3])if f else g),t)
                else:
                    put(tag,(a,d,p,*spec),t);put(tag,(d,a,p,*reversed(spec)),t)
        elif tag=='shared':
            e,c,i,u,v=k[1]
            for a,d in [(u,v),(u[::-1],v[::-1])]:
                put(tag,(e,c,i,a,d),t);put(tag,(c,e,i,d,a),t)
        elif tag in ('X','J','R','U','seven'):
            e,c,a,d,u,v=k[1]
            for f,flip,side,legs in product(b,repeat=4):
                p,q=(a,d)if not legs else(d,a)
                i,j,s,z=(e,c,u,v)if not side else(c,e,v,u)
                if f:
                    r=twin if tag=='seven'else(0,2,1,3)
                    i,j,p,q=(r[y]for y in(i,j,p,q))
                    if tag=='J':
                        s,z=((g[0],g[2],g[1],g[3]) for g in (s,z))
                if flip:
                    if tag=='R':s,z=s[::-1],z[::-1]
                    if tag=='U':s,z=((g[::-1],o)for g,o in (s,z))
                put(tag,(i,j,p,q,s,z),t)
    for nm,vals in tables.items():ensure(sum(vals.values())==n,(nm,'mass'))
    X,J,R,U,Y,mu,N,B,S=(tables[t]for t in ('X','J','R','U','seven','mu','near','bridge','shared'))
    def same(a,b,nm):ensure(dict(a)==dict(b),nm)
    def project(src,fn):
        ans=Counter()
        for key,t in src.items():ans[fn(*key)]+=t
        return ans
    def kind(a,d):return a if a==d and a<=2 else 3 if not(a and d) else 4
    same(project(Y,lambda e,c,a,d,k,l:(e,c,a,d,k)),mu,'Y to mu')
    same(project(Y,lambda e,c,a,d,k,l:(group(e),group(c),group(a),group(d),k,l)),X,'Y to X')
    same(project(X,lambda e,c,a,d,k,l:(e,c,kind(a,d),k,l)),B,'X to bridge')
    same(project(J,lambda e,c,a,d,g,h:(e,c,a,d,g[0],h[0])),X,'J to X')
    same(project(J,lambda e,c,a,d,g,h:(e,c,min(3,kind(a,d)),g)),N,'J to near')
    same(project(R,lambda e,c,a,d,u,v:(e,c,a,d,3-sum(u),3-sum(v))),X,'R to X')
    same(project(R,lambda e,c,a,d,u,v:(flag(e),flag(c),flag(a)+flag(d),u,v)),S,'R to shared')
    same(project(U,lambda e,c,a,d,u,v:(e,c,a,d,u[0],v[0])),R,'U to R')
    same(project(U,lambda e,c,a,d,u,v:(typ(e),flag(c),flag(a),flag(d),*u)),wm,'U to W at e')
    same(project(U,lambda e,c,a,d,u,v:(typ(c),flag(e),flag(d),flag(a),*v)),wm,'U to W at c')
    # Check the exact cancellation behind (1) for each vacancy count.
    for k in V:
        diff=2*(mu[1,2,0,1,k]-mu[1,2,0,2,k])
        ensure(X[1,2,0,1,k,k]==X[1,2,0,2,k,k],'diagonal symmetry')
        ensure(abs(diff)<=sum(B[1,2,3,k,l] for l in V if l!=k),'transport')
    print('Direct ordered table sizes', {t:len(d)for t,d in tables.items()})
    print('All conditional gluing interfaces and both flagged wing marginals agree exactly.')
