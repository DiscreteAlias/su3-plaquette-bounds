"""Rebuild the actual extension rows from their discrete choices."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import product,combinations_with_replacement
from math import ceil
from face_debit import canon,primitive
from probability import cell,sq,FINE,COARSE,G,C,Z,BITS,EXT,conj
from spectrum_audit import channels,GAINS,LOW2,LOW6,spectrum

def blend(terms):
    r=Counter()
    for factor,mass in terms:
        for j,v in mass.items():r[j]+=factor*v
    return r

def quadratic(M,v):
    assert len(v)==len(M) and all(type(x)==int for x in v)
    return blend((v[i]*v[j],M[i][j])for i,j in product(range(len(v)),repeat=2) if v[i]*v[j])

def matrix_q(M,v):
    assert len(v)==len(M) and all(type(x)==int for x in v)
    row=Counter()
    for i,j in product(range(len(v)),repeat=2):
        if v[i]*v[j]:row[M[i][j]]+=v[i]*v[j]
    return row

def support(kind,n):
    assert type(kind)==int and 0<=kind<4 and type(n)==int and 0<=n<1000
    a,b=GAINS[kind]
    if n==0:return 0,0,0
    R=(a or 1)*Q(n,1000-n)
    return a*R/(a+R),b*R/(b+R),-R*R/(4*(min(a,b)+R))

def cube_matrices(k):
    planes=sorted({canon((i,j),(u,v))for i,j,u,v in product(C,repeat=4)})
    def element(plane,i,j):
        s=canon(*plane,(i,j))
        p=k['faces',s]
        return {p:1} if any(x==y for x,y in s) else {p:2,k['old','one']:-1}
    assert len(planes)==34 and planes[0]==((0,0),(0,0))
    return [[[element(plane,i,j)for j in C]for i in C] for plane in planes]

def output(k,tag,i,j,g,h,sign):
    s=1 if sign==1 else 2
    return [(k[cell(tag,x,y,s,s,g,h)],v*w) for (x,v),(y,w) in
            product(channels(i,sign,tag!='seven'),channels(j,sign,tag!='seven'))]

def caps(k,e,data,mats):
    tab,M,hist=data
    actual={}
    dc=defaultdict(lambda:[Counter(),Counter()])
    byp=defaultdict(list)
    owner={}
    for tag in ('J','seven'):
        L=C if tag=='J' else Z
        H=EXT[tag]
        inputs=range(len(L)-1)
        for z,(i,j,g,h) in enumerate(product(inputs,inputs,H,H)):
            A=[[k[cell(tag,i,j,x,y,g,h)]for y in L]for x in L]
            assert all(A[x][y]==A[y][x]for x,y in product(L,L))
            p=A[0][0]
            F=Counter(A[0][1:3]);U=Counter(A[0][3:])
            O=Counter(A[x][y]for x,y in product(L[1:],repeat=2))
            T=output(k,tag,i,j,g,h,1)
            assert (i,j,p,F,U,O,T)==tab[tag][z]
            actual[tag,z]=(i,j,p,F,U,O,T,output(k,tag,i,j,g,h,-1))
            if tag=='J' and i==j==0:
                assert A==M[z]
                byp[p].append((g,h,A))
                for x,y in product(C,C):
                    assert owner.setdefault(A[x][y],p)==p
                for r in (0,1):
                    j0=k['DC',r,p]
                    dc[tag,z][r][j0]+=1
                    dc['seven',4*g[0]+h[0]][r][j0]+=1
    assert dc==hist and len(dc)==416
    assert len(byp)==119 and sum(len(t)for t in byp.values())==400
    for p,entries in byp.items():
        u,v,base=entries[0]
        assert {(x,y)for x,y,_ in entries}=={(u,v),(v,u),(conj(u),conj(v)),(conj(v),conj(u))}
        for x,y,mat in entries:
            perm=C if (x,y) in ((u,v),(v,u)) else COARSE
            assert mat==[[base[perm[i]][perm[j]] for j in C] for i in C]
    for typ,ix in enumerate(((1,2),(3,))):
        r=Counter()
        for z in range(400):r.update(dc['J',z][typ])
        for i,j in product(ix,C):r.subtract(mats[0][i][j])
        assert dict(primitive(r))==e[12600+typ]
    return actual,dc,byp,owner

def split_test(event,dc,tag,z,cfg):
    assert all(type(x)==int for x in cfg)
    i,j,p,F,U,O,T,W=event[tag,z]
    paired,n,*vals=cfg
    assert paired in (0,1) and 0<=n<1000
    targets=T+W if paired else T
    h=Q(1,paired+1)
    r=Counter()
    if i==j==0:
        ell,=vals
        ell=Q(ell,1000)
        assert 0<ell<2 and len(targets)==paired+1
        r[p]=-LOW6*(2*ell-ell*ell)
        for factor,cap in zip(GAINS[paired],dc[tag,z]):
            for idx,v in cap.items():r[idx]-=LOW6*2*ell*factor*v
        for out,_ in targets:r[out]+=h
    else:
        assert len(vals)==len(targets) and min(vals)>0
        r[p]=-LOW2
        for factor,mass in zip(support(paired,n),(F,U,O)):
            for idx,v in mass.items():r[idx]-=LOW2*factor*v
        for (out,cost),scale in zip(targets,vals):
            v=Q(scale,10000)
            r[p]+=h*v
            r[out]+=h*cost/v
    # Round toward +infinity after combining coincident columns.
    return {idx:ceil(c*10**10) for idx,c in r.items() if c}

def form_choices(k):
    """Independent indexing for general Gram directions (kind M)."""
    for tag in ('X','J','R','seven','U'):
        L=Z if tag=='seven' else C
        dual=FINE if tag=='seven' else COARSE
        states=list(product(L,EXT[tag]))
        for x,y in combinations_with_replacement(L,2):
            if (x,y)<=tuple(sorted((dual[x],dual[y]))):
                yield tag+'Seam',tag,states,x,y
        for (i,g),(j,h) in combinations_with_replacement(states,2):
            if tag=='U' and not (g[1] and h[1]):continue
            if (tag,(i,j,0,0,g,h))==cell(tag,i,j,0,0,g,h):
                yield tag+'Axial',tag,L,(i,g),(j,h)
def form(k,choice,v):
    label,tag,S,l,r=choice
    assert len(v)==len(S) and all(type(x)==int for x in v)
    result=Counter()
    for ix,iy in product([i for i,x in enumerate(v) if x],repeat=2):
        if label.endswith('Seam'):
            (i,g),(j,h)=S[ix],S[iy]
            u,w=l,r
        else:
            (i,g),(j,h)=l,r
            u,w=S[ix],S[iy]
        result[k[cell(tag,i,j,u,w,g,h)]]+=v[ix]*v[iy]
    return label,result

def pair_choices(k):
    """Paired output choices (kind Q)."""
    for tag in ('X','J','R','seven','U'):
        inputs=range(6 if tag=='seven' else 3)
        for (i,g),(j,h) in combinations_with_replacement(product(inputs,EXT[tag]),2):
            if tag=='U' and not (g[1] and h[1]):continue
            yield tag+'Pair',k[cell(tag,i,j,0,0,g,h)],output(k,tag,i,j,g,h,1)
            if i==j==0:
                for t in inputs[1:]:
                    shots=channels(t,1,tag!='seven')
                    yield tag+'LegPair',k[cell(tag,0,0,t,t,g,h)],[
                        (k[cell(tag,1,1,u,v,g,h)],a*b)for (u,a),(v,b) in product(shots,repeat=2)]

def projector_choices(k):
    """Legacy occupied channels (kind P)."""
    for i,j,h in product(range(6),range(6),C):
        yield 'jointSplit',k[sq(i,j,0,0,h)],[(k[sq(x,y,1,1,h)],a*b)
            for (x,a),(y,b) in product(channels(i,1,False),channels(j,1,False))]
    for i,h in product(range(1,6),C):
        yield 'legSplit',k[sq(0,0,i,i,h)],[(k[sq(1,1,x,y,h)],a*b)
            for (x,a),(y,b) in product(channels(i,1,False),repeat=2)]
    for i,j in product(range(3),repeat=2):
        choices=[(x,y,u*v)for (x,u),(y,v) in product(channels(i,1,True),channels(j,1,True))]
        for g in G:
            def near(x,y,u):
                return k['near',min((x,y,u,g),(COARSE[x],COARSE[y],COARSE[u],conj(g)))]
            yield 'histSplit',near(i,j,0),[(near(x,y,1),v)for x,y,v in choices]
        for g,h in product(C,C):
            if (g,i)>(h,j):continue
            def bridge(x,y,u):
                return k['bridge',min((m[r],m[s],m[u],p,q)
                      for r,s,p,q in ((x,y,g,h),(y,x,h,g))for m in (Z,COARSE))]
            yield 'pairSplit',bridge(i,j,0),[(bridge(x,y,1),v)for x,y,v in choices]

def channel_test(choice,v):
    label,j,targets=choice
    assert len(v)==len(targets) and all(type(x)==int and x>0 for x in v)
    r=Counter({j:-int(9*spectrum()[0]**4*10**8)})
    for (idx,c),t in zip(targets,v):r[idx]+=ceil(10**8*c*sum(v)/t)
    return label,r

def audit(d,B,mats,data,pack,used):
    import gram
    k,e,a,c,t,n=d
    assert cube_matrices(k)==mats
    events,dc,byp,owner=caps(k,e,data,mats)
    M=data[1]
    # Legacy Gram entries and wing blocks are generator inputs. Their
    # directional contractions and all row numbers are checked here.
    forms=list(form_choices(k))
    pairs=list(pair_choices(k))
    projectors=list(projector_choices(k))
    oldforms=list(gram.tests(k))
    j=51113
    counts=Counter()
    charged=Counter()
    support_by_p=Counter()
    def expect(label,r,seen=None):
        nonlocal j
        q=primitive(r)
        if not q or (seen is not None and q in seen):return
        if seen is not None:seen.add(q)
        assert (n[j],a[j])==(label,dict(q)),(j,label,n[j],a[j],dict(q))
        counts[label]+=1
        if j in used:
            charged[label]+=1
            if label=='half400':
                key,={owner[idx]for idx in a[j]}
                support_by_p[key]+=1
        j+=1
    for p in byp:expect('DCmass',{p:1,k['DC',0,p]:-1,k['DC',1,p]:-1})
    for (directions,K,tests,arms,slices),extra in [(z,[]) for z in pack[0]]+pack[1]:
        seen=set()
        for i,v in directions:
            assert type(i)==int and 0<=i<400
            expect('half400',matrix_q(M[i],v),seen)
        seen=set()
        for z,l,kind in K:
            assert type(z)==int and 0<=z<400
            r=blend(zip(GAINS[kind],dc['J',z]))
            r.subtract(blend(zip(support(kind,l),events['J',z][3:6])))
            expect('DCsupport',r,seen)
        seen=set()
        for tag,z,cfg in tests:
            assert type(z)==int and (tag,z) in events
            expect('split'+tag+str(cfg[0]),split_test(events,dc,tag,z,cfg),seen)
        for idx,v in arms:
            assert type(idx)==int and 0<=idx<34 and len(v)==16 and any(v)
            r=quadratic(list(B.values())[idx],v)
            expect('arm',{39934+i:w for i,w in r.items()})
        for idx,v in slices:
            assert type(idx)==int and 0<=idx<34
            expect('slice',quadratic(mats[idx],v))
        groups=defaultdict(lambda:defaultdict(list))
        for kind,i,v in extra:
            assert type(i)==int and i>=0 and kind in 'MQOP'
            groups[kind][i].append(v)
        for kind in 'MQOP':
            for i in (sorted(groups[kind]) if kind!='P' else groups[kind]):
                for v in groups[kind][i]:
                    if kind=='M':expect(*form(k,forms[i],v))
                    if kind=='Q':expect(*channel_test(pairs[i],v))
                    if kind=='P':expect(*channel_test(projectors[i],v))
                    if kind=='O':
                        label,size,entries=oldforms[i]
                        assert len(v)==size and all(type(x)==int for x in v)
                        r=Counter()
                        for (x,y,key),factor in entries.items():r[key]+=v[x]*v[y]*factor
                        expect(label,r)
    assert j==69454
    assert len(support_by_p)==119 and sum(support_by_p.values())==1146
    assert all(i in pack[-2] for i,label in enumerate(n[:j]) if label in {'half400','DCmass','DCsupport','arm','slice','capGain'})
    print('Ordered matrices',sum(map(len,byp.values())),'orbits',len(byp),'multiplicity',Counter(map(len,byp.values())))
    print('Rebuilt extension rows',sum(counts.values()),'charged',sum(charged.values()))
    for label in ('DCmass','half400','DCsupport','splitJ0','splitJ1','splitseven0','splitseven1','arm','slice'):
        print(label,counts[label],charged[label])
    print('Remaining general directions',sum(counts.values())-sum(counts[label] for label in
          ('DCmass','half400','DCsupport','splitJ0','splitJ1','splitseven0','splitseven1','arm','slice')))
