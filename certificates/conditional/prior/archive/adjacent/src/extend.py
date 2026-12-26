"""Adjacent marks and site tests on spatial representation marginals."""
from model import *
from functools import lru_cache
from math import lcm
from pathlib import Path
from mixed import fusion,VAC
here=Path(__file__).resolve().parent
def groups(g):return (g[0],g[1]+g[6],g[2]+g[7],g[3],g[4],g[5])
def status(c,a,b):
    return (3 if a and b else int(a or b)) if not c else (5 if a and b else 4 if a or b else 2)
def shifts(w):
    for x in (w,w[::-1]):
        for j in range(4):yield x[j:]+x[:j]
@lru_cache(None)
def wings(w):return sorted(set(shifts(w))|set(shifts(tuple((c,b,a) for c,a,b in w))))
B=range(2)
@lru_cache(None)
def wingorbits():
    return sorted({wings(w)[0] for w in it.product(list(it.product(B,repeat=3)),repeat=4)})
def cnt(w):
    t=[0]*6
    for triple in w:t[status(*triple)]+=1
    return tuple(t)
def endpoint(e,w):
    return (e,tuple(sorted((w[0][2]+w[2][2],w[1][2]+w[3][2]))))
@lru_cache(None)
def four_parallel(w):
    # cube_repr records the marginal on the four x-links and the legs
    # of the first face of each orbit.
    return cube_marg[w]
cube_marg={}
def cube_repr():
    edges=[(a,t) for a in range(3) for t in it.product(B,repeat=2)]
    def edge(a,p):return edges.index((a,tuple(p[i] for i in range(3) if i!=a)))
    perms=[]
    for v,flip in it.product(it.permutations(range(3)),it.product(B,repeat=3)):
        perm=[]
        for a,t in edges:
            p=list(t);p.insert(a,0)
            perm.append(edge(v.index(a),tuple(p[v[i]]^flip[i] for i in range(3))))
        perms.append(perm)
    seen=set()
    for w in it.product(B,repeat=12):
        if w in seen:continue
        orbits=sorted({tuple(w[i] for i in v) for v in perms})
        seen.update(orbits)
        agg=Counter()
        for x in orbits:agg[(x[0],(x[2],x[6],x[4]),(x[1],x[10],x[8]))]+=1
        t=Counter((x[0],x[2],x[4]+x[6],x[1],x[3]) for x in orbits)
        cube_marg[w]={k:F(m,len(orbits)) for k,m in sorted(t.items())}
        yield w,agg,len(orbits)
def vertex():
    for v in it.combinations_with_replacement(it.combinations_with_replacement(Z,2),3):
        u=tuple(sorted(tuple(sorted((bar[x],bar[y]))) for x,y in v))
        if u<v:continue
        ts=sorted(a for pair in v for a in pair if a)
        if ts.count(6)<=1:
            allowed={VAC}
            for i in ts:
                if i!=6:allowed={s for r in allowed for s in fusion(r,L[i])}
            if not ((6 in ts and any(sum(z)>=3 for z in allowed)) or (6 not in ts and VAC in allowed)):continue
        agg=Counter();angles=Counter()
        for p in sorted({v,u}):
            for a,q in enumerate(p):
                other=p[:a]+p[a+1:]
                totals=tuple(sorted(sum(x!=0 for x in y) for y in other))
                for e in q:
                    agg[part(e),totals]+=1
                    for t in other:
                        for b in t:angles[e,bar[b]]+=1
        yield v,agg,angles
def part(e):return 0 if not e else 1 if e<=2 else 2
def run(features='bgcs'):
    keys,eq,ub,cost,total,names=emit()
    def var(name):
        j=len(keys)
        if name in keys:raise ValueError(name)
        keys[name]=j
        return j
    def add(t,j,w):
        if w:t[j]=t.get(j,0)+w
    def condition(t,tag=None):
        d={j:w for j,w in t.items() if w}
        if not d:return
        r=lcm(*(a.denominator for a in d.values()))
        ii={j:int(a*r) for j,a in d.items()}
        if tag is None:eq.append(ii)
        else:ub.append(ii);names.append(tag)
    def block(d):
        for r in d.values():condition(r)
    def sq(e,c,a,b,k):return keys[(*flips(e,c,a,b),k)]
    def hist(e,g):return keys['hist',e,g]
    one=keys['old','one']
    if 'b' in features:
        WS=defaultdict(dict);CT=defaultdict(dict);EN=defaultdict(dict)
        INC=defaultdict(dict);CU=defaultdict(dict);ANG=defaultdict(dict)
        wingcols={}
        for f in range(3):
            for w in wingorbits():
                j=var(('wing',f,w))
                vs=wings(w)
                wingcols[f,w]=j
                if f==0:add(CT[cnt(w)],j,-1)
                for t in vs:
                    c,a,b=t[0];tr=t[1][2]+t[3][2]
                    k=sum(1-i[0] for i in t[1:])
                    add(WS[f,c,a,b,k],j,F(1,len(vs)))
                    add(EN[endpoint(f,t)],j,F(1,len(vs)))
                    add(INC[int(f>0),c,a,b,tr],j,F(1,len(vs)))
                    add(INC[b,a,c,int(f>0),tr],j,F(-1,len(vs)))
                    add(CU[bool(f),t[0],t[1]],j,F(1,len(vs)))
        for e,c,a,b,k in it.product(Z,Z,Z,Z,range(4)):
            j=sq(e,c,a,b,k)
            add(WS[part(e),int(c!=0),int(a!=0),int(b!=0),k],j,-1)
            add(ANG[e,b],j,-1)
        for key,j in keys.items():
            if key[0]=='cnt':add(CT[groups(key[1])],j,1)
        block(WS);block(CT);block(INC)
        if 'c' in features:
            for w,agg,nn in cube_repr():
                j=var(('cube',w))
                for d,m in agg.items():add(CU[d],j,F(-m,nn))
            block(CU)
        if 'g' in features:
            for v,agg,angles in vertex():
                j=var(('vertex',v))
                for x,m in agg.items():add(EN[x],j,F(-m,sum(agg.values())))
                for x,m in angles.items():add(ANG[x],j,F(m,sum(angles.values())))
            block(EN);block(ANG)
        if 's' in features:
            for pattern in [(),(1,),(1,3)]:
                for kind in range(3):
                    tp=defaultdict(dict)
                    def group(t):
                        c,a,b=t
                        if kind==0:return int(any(t))
                        if kind==1:return c
                        return int(a or b)
                    for w in wingorbits():
                        vs=wings(w);j=wingcols[0,w]
                        for t in vs:
                            if any(any(t[i]) for i in pattern):continue
                            add(tp[group(t[0]),group(t[2])],j,F(1,len(vs)))
                    for a in [1,2,3,4,6,8,10,12,16,24,32,60]:
                        d={}
                        for (x,y),row in tp.items():
                            for j,f in row.items():add(d,j,f*(10 if x else -a)*(10 if y else -a))
                        condition(d,'site')
    if 's' in features:
        for cls in range(1,8):
            def col(i):
                return keys['cnt',tuple(4-i if r==0 else i if r==cls else 0 for r in range(8))]
            for a in [1,2,3,4,6,8,10,12,16,24,32,50]:
                condition({col(0):2*a*a,col(1):-16*a,col(2):256},'siteClass')
    if 'h' in features:
        # Four opposite classes. Keep a pair of vacant legs and each coherent
        # fundamental sign distinct. Class 3 of the pair is the remainder.
        H=range(4)
        from rows import counts
        hist3=list(counts(3,4))
        def histY(g):return (g[0],g[2],g[1],g[3])
        def hx(e,c,t,g):
            return ('near',min((e,c,t,g),(hb[e],hb[c],hb[t],histY(g))))
        def pair(e,c,t,g):
            label=hx(e,c,t,g)
            return keys[label] if label in keys else var(label)
        hb=[0,2,1,3]
        near=defaultdict(dict);coarse=defaultdict(dict)
        for e,c,g in it.product(H,H,hist3):
            gg=tuple(b+int(u==c) for u,b in enumerate(g))
            ed=e if e<3 else 5
            d={hist(ed,gg):-gg[c]}
            for t in H:
                j=pair(e,c,t,g)
                add(d,j,4);add(near[e,c,t,g[0]],j,1)
            condition(d)
        for e,c,a,b,k in it.product(Z,Z,Z,Z,range(4)):
            add(near[min(3,e),min(3,c),a if a==b and a<3 else 3,k],sq(e,c,a,b,k),-1)
        block(near)
        for g in hist3:
            def oriented(e,c,t):
                return pair(e,c,t,g)
            d={one:1}
            for t in H:
                add(d,oriented(1,1,t),10**9)
                add(d,oriented(0,0,t),-51200000)
            condition(d,'nearRotate')
            for e,c in it.product(range(3),repeat=2):
                x=[{1:236669},{2:33334,3:207182},{0:4695,3:231500}]
                for h in [4,14,30,50,69,86,96]:
                    d={oriented(e,c,0):-286800}
                    for i,(j,z) in enumerate(x[e].items()):
                        for l,(a,w) in enumerate(x[c].items()):
                            u=(1 if not e else F(100-h if i else h,100))
                            v=(1 if not c else F(100-h if l else h,100))
                            add(d,oriented(j,a,1),int(z*w*F(1,10000)/u/v)+1)
                    condition(d,'nearChannel')
            for e,c in [(1,0),(0,1)]:
                d={oriented(e,c,0):-121000}
                for i,w in zip((2,3),(1000000,3108000)):
                    add(d,oriented(i if e else 1,1 if e else i,1),w)
                condition(d,'nearSplit')
        # A projected higher neighbor paired with three empty wings.
    if 'g' in features:
        for scale in (8,):
            d={keys['cnt',(3,0,0,0,0,0,1,0)]:-1}
            for h,c,a,k in it.product(range(3,7),Z,Z,range(4)):
                add(d,sq(h,c,a,h,k),scale)
            condition(d,'GaussPair')
    if 'r' in features:
        for a,b in it.combinations_with_replacement(range(6),2):
            if (a,b)>tuple(sorted((bar[a],bar[b]))):continue
            for i,j in it.permutations(range(6),2):
                for k in range(4):
                    for alpha in (2,10,30,120):
                        v={sq(i,i,a,b,k):alpha*alpha}
                        add(v,sq(i,j,a,b,k),-20*alpha)
                        for l in range(4):add(v,sq(j,j,a,b,l),100)
                        condition(v,'across')
        for i,j in it.product(range(1,3),repeat=2):
            x=[{1:236669},{2:33334,3:207182},{0:4695,5:231500}]
            for k in range(4):
                for v in [(1,1,1,2),(1,2,2,10),(1,2,4,16),(1,4,2,16),(2,1,1,1)]:
                    d={sq(i,j,0,0,k):-286800}
                    for h,((a,z),(b,w)) in enumerate(it.product(x[i].items(),x[j].items())):
                        add(d,sq(a,b,1,1,k),int(F(z*w*sum(v),10000*v[h]))+1)
                    condition(d,'oppositeSplit')
    if 'p' in features:
        # Both marks, complete label pair, number of other vacant neighbours at each.
        K=range(4)
        from rows import counts
        H=range(4)
        ts=range(5)
        opp=[0,2,1,3,4]
        def canonical(e,c,t,k,l):
            e0,c0,t0=opp[e],opp[c],opp[t]
            return ('bridge',min((e,c,t,k,l),(c,e,t,l,k),(e0,c0,t0,k,l),(c0,e0,t0,l,k)))
        def bridge(e,c,t,k,l):
            code=canonical(e,c,t,k,l)
            return keys[code] if code in keys else var(code)
        def leg(a,b):
            if a==b and a<3:return a
            return 3 if (not a or not b) else 4
        marg=defaultdict(dict)
        for e,c,a,b,k in it.product(Z,Z,Z,Z,K):add(marg[min(e,3),min(c,3),leg(a,b),k],sq(e,c,a,b,k),-1)
        for e,c,t,k,l in it.product(H,H,ts,K,K):add(marg[e,c,t,k],bridge(e,c,t,k,l),1)
        block(marg)
        for k,l in it.combinations_with_replacement(K,2):
            def pr(e,c,t):return bridge(e,c,t,k,l)
            d={one:1}
            for t in ts:
                add(d,pr(1,1,t),10**9);add(d,pr(0,0,t),-51200000)
            condition(d,'bridgeRotate')
            for e,c in it.product(range(3),repeat=2):
                if k==l and e>c:continue
                x=[{1:236669},{2:33334,3:207182},{0:4695,3:231500}]
                for h in [6,22,40,60,78,94]:
                    d={pr(e,c,0):-286800}
                    for i,(j,z) in enumerate(x[e].items()):
                        for r,(a,w) in enumerate(x[c].items()):
                            u=(1 if not e else F(100-h if i else h,100))
                            v=(1 if not c else F(100-h if r else h,100))
                            add(d,pr(j,a,1),int(z*w*F(1,10000)/u/v)+1)
                    condition(d,'bridgeChannel')
        # A second projection retaining which of the two bent neighbors are
        # vacant, together with the straight one, at both parallel edges.
        def canon2(e,c,s,u,v):
            return ('shared',min((e,c,s,u,v),(c,e,s,v,u),(e,c,s,u[::-1],v[::-1]),(c,e,s,v[::-1],u[::-1])))
        def ex(e,c,s,u,v):
            code=canon2(e,c,s,u,v)
            return keys[code] if code in keys else var(code)
        match=defaultdict(dict);link=defaultdict(dict);bend=defaultdict(dict)
        for e,c,s,u,v in it.product(B,B,range(3),it.product(B,repeat=3),it.product(B,repeat=3)):
            j=ex(e,c,s,u,v)
            add(match[e,c,s,u],j,1)
            add(link[e,c,s,3-sum(u),3-sum(v)],j,1)
            add(bend[e,c,s,u[0],v[0]],j,1)
        for (f,w),j in wingcols.items():
            for vs in wings(w):
                (c,a,b),z,y,r=vs
                add(match[int(f>0),c,a+b,(z[0],y[0],r[0])],j,F(-1,len(wings(w))))
        for e,c,t,k,l in it.product(H,H,ts,K,K):
            add(link[int(e>0),int(c>0),[0,2,2,1,2][t],k,l],bridge(e,c,t,k,l),-1)
        for w,agg,nn in cube_repr():
            j=keys['cube',w]
            for (e,c,s,r,z),wgt in four_parallel(w).items():add(bend[e,c,s,r,z],j,-wgt)
        block(match);block(link);block(bend)
    if 'w' in features:
        # The other three wings have fixed opposite bits g, initial and
        # terminal leg patterns p,q. Weight v_p v_q is unchanged by insertion.
        collect=defaultdict(Counter)
        def bits(v):return sum(x<<i for i,x in enumerate(v))
        for (f,w),j in wingcols.items():
            vs=wings(w)
            for t in vs:
                (c,a,b)=t[0]
                g,p,q=tuple(map(bits,zip(*t[1:])))
                if g>int(f'{g:03b}'[::-1],2):continue
                if f==0 and c==0:collect[g,p,q,'vac'][j]+=F(1,len(vs))
                if f==1 and c==1:collect[g,p,q,'occ'][j]+=F(1,len(vs))
                if c==a==b:collect[g,p,q,(f,c)][j]+=F(1,len(vs))
        for g in [0,1,2,3,5,7]:
            tail=Counter()
            for a,b in it.product(Z,Z):
                if a==6 or b==6:tail[sq(0,0,a,b,3-g.bit_count())]+=1
            for v in [(i,) for i in range(8)]+list(it.combinations(range(8),2))+[tuple(range(8))]+[tuple(i for i in range(8) if i>>j&1==r) for r in [0,1] for j in range(3)]:
                def lift(row,u,s):
                    for p,q in it.product(v,repeat=2):
                        for j,w in collect[g,p,q,u].items():add(row,j,w*s)
                for i,z in [(1,10243032),(2,162280)]:
                    row={}
                    lift(row,(i,1),10**8);lift(row,(0,0),-z)
                    condition(row,'wingLoop')
                row={}
                lift(row,(1,1),1000);lift(row,(2,1),3108);lift(row,(1,0),-121)
                condition(row,'wingOccupied')
                row={j:898*w for j,w in tail.items()}
                lift(row,'occ',10000);lift(row,'vac',-898)
                condition(row,'wingVacant')
                if 'f' in features:
                    for r,h,q,w in [(1,1,0,1077),(1,3,0,2423),(1,1,F(3,2),1554),(1,3,F(3,2),2900),(F(59,10),F(59,100),0,2700)]:
                        row={}
                        lift(row,(1,1),r*10000);lift(row,(2,1),h*10000);lift(row,(0,1),int(q*10000))
                        lift(row,(1,0),-w)
                        condition(row,'wingFilter')
    if 'f' in features:
        # Star (4),(5) at a specified input and conditional parallel event.
        def filtered(get):
            for occupiedLeft in (True,False):
                def u(i,j,s):return get(i,j,s) if occupiedLeft else get(j,i,s)
                for a in (1,2):
                    b=3-a
                    src=u(a,0,0)
                    rev=u(b,a,a)
                    sym=u(3,a,a)
                    adj=u(3,b,b)
                    zero=u(0,b,b)
                    for ww,zz in ((1,0),(1,15),(3,0),(3,15)):
                        d={src:-404-673*ww-318*zz//10}
                        for j,t in [(rev,10000),(sym,ww*10000),(adj,ww*10000),(zero,zz*1000)]:add(d,j,t)
                        condition(d,'parallelFilter')
                    d={src:-27}
                    for j,t in [(rev,590),(sym,59),(adj,59)]:add(d,j,t)
                    condition(d,'parallelYoung')
        for g in hist3:filtered(lambda e,c,t:pair(e,c,t,g))
        for k,l in it.combinations_with_replacement(K,2):filtered(lambda e,c,t:bridge(e,c,t,k,l))
        for k in K:
            for flip in (False,True):
                def jj(r):return sq(1,r,1,1,k) if flip else sq(r,1,1,1,k)
                src=sq(0,1,0,0,k) if flip else sq(1,0,0,0,k)
                row={src:-27}
                for i,q in [(2,590),(3,59),(5,59)]:add(row,jj(i),q)
                condition(row,'squareYoung')
    if (here/(features+'.json')).exists():
        import json
        from gram import loadtests
        loadtests(keys,json.loads((here/(features+'.json')).read_text()),condition)
    if (here/(features+'-channels.json')).exists():
        import json
        from channels import load
        load(keys,json.loads((here/(features+'-channels.json')).read_text()),condition)
    return keys,eq,ub,cost,total,names
