"""One probability law on the marked square and both exterior triples.
Oriented square labels are cyclic. The two triples are based at e and c.
"""
from common import *
from math import gcd,lcm
from time import monotonic
P=list(it.product(B,repeat=3))
G=list(g for g in it.product(range(4),repeat=4) if sum(g)==3)
U=list(it.product(P,B))
def hg(g):return g[0],g[2],g[1],g[3]
def T(a,b):return a if a==b and a<=2 else 4 if a and b else 3
def occ(u):return int(u!=0)
def occ2(a,b):return occ(a)+occ(b)
def cc(x):return min(x,3)
def state(tag,e,c,a,b,g,h):
    a,b=sorted((a,b))
    u,v=(hg(g),hg(h)) if tag=='J' else (g,h)
    conv=bar if tag=='seven' else hb
    d,f=sorted((conv[a],conv[b]))
    r,s=conv[e],conv[c]
    words=[(e,c,a,b,g,h),(c,e,a,b,h,g),(r,s,d,f,u,v),(s,r,d,f,v,u)]
    if tag=='R':words+=[(i,j,l,m,k[::-1],n[::-1])for i,j,l,m,k,n in words]
    if tag=='U':words+=[(i,j,l,m,(k[0][::-1],k[1]),(n[0][::-1],n[1]))for i,j,l,m,k,n in words]
    return (tag,min(words))
def build(features='RJ',orig=None,chosen=None,extra=None):
    keys,eq,ub,cost,total,names=prior() if orig is None else orig
    keys=dict(keys);eq=list(eq);ub=list(ub);names=list(names)
    if chosen is not None:
        ub=[ub[j] for j in chosen];names=[names[j]for j in chosen]
    seen=set()
    def row(src,name=None):
        d={i:x for i,x in src.items() if x}
        if not d:return
        m=lcm(*(z.denominator for z in d.values()))
        d={i:int(x*m) for i,x in d.items()}
        div=gcd(*d.values())
        if div>1:d={i:v//div for i,v in d.items()}
        if name is None and d[min(d)]<0:d={i:-v for i,v in d.items()}
        t=(name,tuple(sorted(d.items())))
        if t in seen:return
        seen.add(t)
        if name is None:eq.append(d)
        else:ub.append(d);names.append(name)
    def col(tag,e,c,a,b,g,h):
        k=state(tag,e,c,a,b,g,h)
        if k not in keys:keys[k]=len(keys)
        return keys[k]
    def P4(tag,e,c,a,b,g,h):return keys[state(tag,e,c,a,b,g,h)]
    def emit(table):
        for d in table.values():row(d)
    def signed(u,c,a,b,k):return keys[sq(u,c,a,b,k)]
    overlap=defaultdict(Counter);bridgeProj=defaultdict(Counter)
    for e,c,a,b,k,l in it.product(H,repeat=6):
        j=col('X',e,c,a,b,k,l)
        if a<=b:overlap[e,c,a,b,k][j]+=1
        bridgeProj[e,c,T(a,b),k,l][j]+=1
    for e,c,a,b,k in it.product(Z,Z,Z,Z,K):
        if cc(a)<=cc(b):overlap[cc(e),cc(c),cc(a),cc(b),k][signed(e,c,a,b,k)]-=1
    for d,t in bridgeProj.items():t[keys[bridge(*d)]]-=1
    emit(overlap);emit(bridgeProj)
    if 'J' in features:
        marginal=defaultdict(Counter);nearby=defaultdict(Counter)
        for e,c,a,b,g,h in it.product(H,H,H,H,G,G):
            j=col('J',e,c,a,b,g,h)
            if a<=b:marginal[e,c,a,b,g[0],h[0]][j]+=1
            nearby[e,c,min(3,T(a,b)),g][j]+=1
        for d,t in marginal.items():t[P4('X',*d)]-=1
        for d,t in nearby.items():t[keys[near(*d)]]-=1
        emit(marginal);emit(nearby)
    if 'R' in features:
        pos=defaultdict(Counter);center=defaultdict(Counter);exterior=defaultdict(Counter)
        for e,c,a,b,u,v in it.product(H,H,H,H,P,P):
            j=col('R',e,c,a,b,u,v)
            pos[occ(e),occ(c),occ2(a,b),u,v][j]+=1
            if a<=b:center[e,c,a,b,3-sum(u),3-sum(v)][j]+=1
            exterior[part(e),occ(c),occ(a),occ(b),u][j]+=1
        for d,t in pos.items():t[keys[shared(*d)]]-=1
        for d,t in center.items():t[P4('X',*d)]-=1
        for w in wingorbits():
            vs=wings(w)
            for f in range(3):
                j=keys['wing',f,w]
                for z in vs:exterior[f,*z[0],tuple(v[0] for v in z[1:])][j]-=F(1,len(vs))
        emit(pos);emit(center);emit(exterior)
    if '7' in features:
        ref=defaultdict(Counter);fine=defaultdict(Counter)
        for e,c,a,b,k,l in it.product(Z,Z,Z,Z,K,K):
            j=col('seven',e,c,a,b,k,l)
            if cc(a)<=cc(b):ref[cc(e),cc(c),cc(a),cc(b),k,l][j]+=1
            if a<=b:fine[e,c,a,b,k][j]+=1
        for d,t in ref.items():t[P4('X',*d)]-=1
        for d,t in fine.items():t[signed(*d)]-=1
        emit(ref);emit(fine)
    if 'U' in features:
        ref=defaultdict(Counter);legs=defaultdict(Counter)
        for e,c,a,b,(u,d),(v,t)in it.product(H,H,H,H,U,U):
            j=col('U',e,c,a,b,(u,d),(v,t))
            if a<=b:ref[e,c,a,b,u,v][j]+=1
            legs[part(e),occ(c),occ(a),occ(b),u,d][j]+=1
        for data,r in ref.items():r[P4('R',*data)]-=1
        for w in wingorbits():
            vs=wings(w)
            for f in range(3):
                j=keys['wing',f,w]
                for z in vs:
                    u=tuple(v[0] for v in z[1:])
                    d=int(all(not(v[1] or v[2]) for v in z[1:]))
                    legs[f,*z[0],u,d][j]-=F(1,len(vs))
        emit(ref);emit(legs)
        # Tests at each end of the same square.
        from strengthen2 import linked
        linked(keys,row)
    if 'V' in features:
        for st in [1,2]:
            d=Counter()
            for code,j in keys.items():
                if code[0]=='cnt':
                    g=code[1]
                    if g[1 if st==1 else 6]==1 and g[0]+g[2]+g[7]==3:d[j]-=3
                if code[0]=='vertex':
                    pairs=code[1]
                    if sorted(sum(bool(t) for t in p) for p in pairs)==[0,1,1] and all(part(t)==st for p in pairs for t in p if t):d[j]+=2
            row(d,'turn')
    def axial(tag,I,J):
        for e,c,g,h in it.product(I,I,J,J):
            if (e,g)>(c,h):continue
            for w in [(1,3),(1,1),(1,6),(2,1),(3,2),(1,2),(1,10)]:
                d=Counter()
                for a,b in it.product(I,repeat=2):
                    d[P4(tag,e,c,a,b,g,h)]+=(w[0] if not a else -w[1])*(w[0] if not b else -w[1])
                row(d,tag+'Leg')
    if 'x' in features:axial('X',H,K)
    if 'r' in features:axial('R',H,P)
    if 'j' in features:axial('J',H,G)
    if 'D' in features or 'C' in features:
        from strength import strengthen
        strengthen(keys,row,features)
    if extra:
        from cuts import load
        load(keys,extra,row)
    return keys,eq,ub,cost,total,names
if __name__=='__main__':
    data=build(sys.argv[1]);print(len(data[0]),len(data[1]),len(data[2]),Counter(k[0]for k in data[0] if len(k)!=5))
