"""Coordinate check on a periodic spatial lattice. This tests the incidence
and symmetry equations, independently of Wilson probabilities or positivity.
Embed disjoint oriented cycles, average all frames and count local events.
"""
from law import *
from verify import dot,ensure
from random import Random

def check_frames(D,n):
    keys,eq,ub,cost,total,names=D
    edges=Counter()
    coords=list(it.product(range(n),repeat=3))
    axes=(1,2,3)
    def shift(p,*directions):
        z=list(p)
        for d in directions:z[abs(d)-1]=(z[abs(d)-1]+(1 if d>0 else -1))%n
        return tuple(z)
    def get(p,d):
        return edges[p,d] if d>0 else bar[edges[shift(p,d),-d]]
    rng=Random(2345)
    def insert(p,loop,t):
        path=[]
        for d in loop:
            if get(p,d):return
            path.append((p if d>0 else shift(p,d),abs(d),t if d>0 else bar[t]))
            p=shift(p,d)
        for q,d,u in path:edges[q,d]=u
    for i in range(2):
        a=rng.choice(axes)
        insert(rng.choice(coords),[a]*n,rng.choice(range(1,7)))
    for i in range(len(coords)):
        a,b=rng.sample(axes,2)
        insert(rng.choice(coords),[a,b,-a,-b],rng.choice(range(1,7)))
    perms=[]
    pairs=list(it.product(range(2),repeat=2))
    for v,s in it.product(it.permutations(range(3)),it.product(range(2),repeat=3)):
        dirs=[(1-2*u)*(a+1) for a,u in zip(v,s)]
        perm=[]
        for a,d in enumerate(dirs):
            for z in pairs:
                y=list(z);y.insert(a,0)
                other={abs(e):j^int(e<0) for j,e in zip(y,dirs)}
                perm.append(4*(abs(d)-1)+pairs.index(tuple(other[i] for i in axes if i!=abs(d))))
        perms.append(perm)
    amt=Counter();carry=Counter()
    rev=[0,2,1,3,4]
    def binc(values,m):
        return tuple(values.count(k) for k in range(m))
    # The four frame choices include both orientations of the marked square.
    for p,order,sign in it.product(coords,it.permutations(axes),it.product([-1,1],repeat=3)):
        x,y,z=[i*j for i,j in zip(order,sign)]
        cube=[]
        for d in (x,y,z):
            l,r=[i for i in (x,y,z) if i!=d]
            for i,j in pairs:
                cube.append(int(bool(get(shift(p,*([l]*i+[r]*j)),d))))
        corner=min(tuple(cube[i]for i in r) for r in perms)
        amt['cube',corner]+=2
        for dual in [0,1]:
            def read(q,d):return bar[get(q,d)] if dual else get(q,d)
            def chain(r):
                return (read(shift(p,x,r),-x),read(shift(p,x),r),read(shift(p,r),-r))
            sea=tuple(map(chain,(y,z,-y,-z)))
            e=read(p,x);c,a,b=sea[0]
            W=tuple(tuple(int(t!=0)for t in u)for u in sea)
            amt['wing',part(e),wings(W)[0]]+=1
            if not e:
                classes=[]
                for cc,aa,bb in sea:
                    m=int(bool(aa))+int(bool(bb))
                    classes.append((0,1 if max(aa,bb)<3 else 6,3)[m] if not cc else (2 if cc<3 else 7,4,5)[m])
                amt['cnt',binc(classes,8)]+=1
            K=[min(g[0],3)for g in sea];g=binc(K[1:],4)
            amt['hist',e if e<3 else 5,binc(K,4)]+=1
            vertex=min(tuple(sorted(tuple(sorted((h[read(p,d)],h[read(p,-d)]))) for d in axes)) for h in (bar,list(range(7))))
            amt['vertex',vertex]+=1
            u=tuple(int(bool(k)) for k in K[1:])
            v=tuple(int(bool(read(shift(p,y,d),x))) for d in (z,y,-z))
            k,l=3-sum(u),3-sum(v)
            # The reflected c-mark opposites point along +x.
            cp=shift(p,y)
            h=binc([min(3,read(shift(cp,d),x)) for d in (z,y,-z)],4)
            dv=int(all(not (read(cp,d) or read(shift(cp,x),d)) for d in (z,y,-z)))
            du=int(all(not(aa or bb)for _,aa,bb in sea[1:]))
            for tag,seq in [('seven',(k,l)),('X',(k,l)),('J',(g,h)),('R',(u,v)),('U',((u,du),(v,dv)))]:
                common=(e,c,a,b)if tag=='seven' else tuple(min(3,i)for i in (e,c,a,b))
                carry[tag,(*common,*seq)]+=1
            carry[e,c,a,b,k]+=1
            r,t=min(e,3),min(c,3)
            w=a if a==b and a<3 else 3
            carry['near',(r,t,w,g)]+=1
            w=w if w!=3 else 4 if a and b else 3
            carry['bridge',(r,t,w,k,l)]+=1
            carry['shared',(int(bool(e)),int(bool(c)),int(bool(a))+int(bool(b)),u,v)]+=1
    for code in keys:
        if len(code)==5 or code[0] in ('near','bridge','shared','X','J','R','seven','U'):amt[code]=carry[code]
    vals=[0]*len(keys)
    for code,value in amt.items():vals[keys[code]]=value
    ensure(dot(total,vals)==len(coords)*96,'square normalization')
    for i,row in enumerate(eq[689:],689):ensure(dot(row,vals)==0,('incidence',i,dot(row,vals)))
    ensure(dot(ub[names.index('GaussPair')],vals)>=0,'Gauss')
    for i,tag in enumerate(names):
        if tag=='turn':ensure(dot(ub[i],vals)>=0,('turn',i))
    for tag,lab,items in [('X',H,range(4)),('J',H,G),('R',H,P),('seven',Z,range(4)),('U',H,U)]:
        ensure(sum(vals[keys[state(tag,*ix)]]for ix in it.product(lab,lab,lab,lab,items,items))==96*n**3,tag)
    print('PASS',n,'periodic side,',len(coords)*96,'oriented samples,',len(eq)-689,'new equalities')
if __name__=='__main__':
    data=build('RJ7xVDCU',prior(False))
    for n in [4,6]:check_frames(data,n)
