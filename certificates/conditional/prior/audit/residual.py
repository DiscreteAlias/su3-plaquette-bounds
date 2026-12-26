"""Independent finite arithmetic and cap proofs on the archive's row data.
Run python3 -B residual.py /path/to/archive. Use a trusted archive only.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from math import gcd
import sys,json

def need(ok,msg):
    if not ok: raise ArithmeticError(msg)
def read(path):
    def unique(pairs):
        obj=dict(pairs)
        need(len(pairs)==len(obj),'duplicate JSON name')
        return obj
    return json.loads(path.read_text(),object_pairs_hook=unique)

def typ(k): return 'mu' if len(k)==5 and isinstance(k[0],int) else k[0]
def mass(k):
    """Number of ordered atoms per stored coordinate."""
    f=typ(k)
    bar=(0,2,1,4,3,5,6)
    h=(0,2,1,3,4)
    if f=='mu':
        e,c,a,b,n=k
        return len({(p[e],p[c],p[x],p[y]) for p in [bar,range(7)] for x,y in [(a,b),(b,a)]})
    if f=='near':
        e,c,t,g=k[1]
        return 1+int((e,c,t,g)!=(h[e],h[c],h[t],(g[0],g[2],g[1],g[3])))
    if f=='bridge':
        e,c,t,m,n=k[1]
        return len({(p[x],p[y],p[t],i,j) for p in [range(5),h] for x,y,i,j in [(e,c,m,n),(c,e,n,m)]})
    if f=='shared':
        e,c,t,m,n=k[1]
        return len({(x,y,i[::s],j[::s]) for s in (1,-1) for x,y,i,j in [(e,c,m,n),(c,e,n,m)]})
    if f in ('wing','cube','vertex','cnt','hist'):return 1
    need(f in ('X','J','R','seven','U'),k)
    e,c,a,b,m,n=k[1]
    obs=set()
    for swap,flip,rev,dual in product((0,1),repeat=4):
        inv=(bar if f=='seven' else h) if dual else range(7)
        def geo(t):
            if rev and f=='R':return t[::-1]
            if rev and f=='U':return (t[0][::-1],t[1])
            if dual and f=='J':return t[0],t[2],t[1],t[3]
            return t
        r,s,i,j=(c,e,n,m) if swap else (e,c,m,n)
        u,v=(b,a) if flip else (a,b)
        obs.add((inv[r],inv[s],inv[u],inv[v],geo(i),geo(j)))
    return len(obs)

def combination(rows,target):
    """Find, then verify, exact coefficients summing rows to target."""
    equations=defaultdict(dict)
    for n,r in enumerate(rows):
        for j,c in r.items():
            if c: equations[j][n]=c
    need(set(equations)==set(target),('missing entries',len(equations),len(target)))
    pivots={}
    for col,d in sorted(equations.items(),key=lambda x: len(x[1])):
        v=Q(target[col])
        while d:
            i=min(d)
            c=Q(d.pop(i))
            if not c:continue
            if i not in pivots:
                pivots[i]=({j:q/c for j,q in d.items() if q},v/c)
                break
            prev,base=pivots[i]
            v-=c*base
            for j,q in prev.items():d[j]=d.get(j,0)-c*q
        else:need(v==0,('inconsistent cap system',col,v))
    coeff=[Q(0)]*len(rows)
    for i in sorted(pivots,reverse=True):
        d,v=pivots[i]
        coeff[i]=v-sum(q*coeff[j] for j,q in d.items())
    out=Counter()
    for c,r in zip(coeff,rows):
        for j,z in r.items():out[j]+=z*c
    need(dict(out)==target,'cap linear combination')

def caps(data):
    keys,eq,ineq,cost,tot,names=data
    y=keys['y',]
    need(sorted(keys.values())==list(range(len(keys))) and cost=={y:10000},'objective')
    need(len(names)==len(ineq),'inequality names')
    for r in [*eq,*ineq,tot]:
        need(all(type(i) is type(a) is int and 0<=i<len(keys) for i,a in r.items()),'coefficient')
    tag=[None]*len(keys)
    by=defaultdict(dict)
    for k,i in keys.items():
        tag[i]=t=typ(k)
        if t not in ('sl','old','floor','y'):by[t][i]=mass(k)
    need(by['mu']==tot and sum(tot.values())==7**4*4,'normalization')
    groups=defaultdict(list)
    for r in eq:groups[frozenset(tag[j] for j,v in r.items() if v)].append(r)
    known={'mu'}
    for child,parent in [('hist','mu'),('near','mu'),('wing','mu'),('bridge','mu'),
                         ('vertex','mu'),('cube','wing'),('shared','wing'),('X','mu'),
                         ('J','X'),('R','X'),('seven','mu'),('U','R')]:
        if child not in by:continue
        need(parent in known,'order')
        diff=by[child] | {i:-w for i,w in by[parent].items()}
        combination(groups[frozenset((child,parent))],diff)
        known.add(child)
    old={k[1]:i for k,i in keys.items() if typ(k)=='old'}
    one=old['one']
    onmu=groups[frozenset(('mu','old'))]
    expansions={}
    for name,i in old.items():
        if name in ('U','z'):continue
        row,=[r for r in onmu if r.get(i)]
        need(row[i]==1 and all(j in tot for j in row if j!=i),name)
        expansions[name]={j:-a for j,a in row.items() if j!=i}
    need(expansions['one']==tot,'old one')
    # Only collapse k-summed events along literal dihedral equations.
    parents={k[:-1]:k[:-1] for k in keys if typ(k)=='mu'}
    def rep(w):
        while parents[w]!=w:w=parents[w]
        return w
    def unmark(w):return {keys[w+(n,)]:1 for n in range(4)}
    rev={i:k[:-1] for k,i in keys.items() if typ(k)=='mu'}
    for r in groups[frozenset(('mu',))]:
        if len(r)!=8 or set(r.values())!={-1,1}:continue
        u,v=(rev[next(i for i,z in r.items() if z==s)] for s in (-1,1))
        if r==({i:-1 for i in unmark(u)}|unmark(v)):parents[rep(u)]=rep(v)
    def collapse(d):
        out=Counter()
        for w in parents:
            vals={d.get(i,0) for i in unmark(w)}
            need(len(vals)==1,('k dependence',w))
            out[rep(w)]+=vals.pop()
        return out
    aggs={s:collapse(d) for s,d in expansions.items()}
    p=Counter()
    for name,fac in [('one',1),('q',-4),('o',1),('a',1),('h',2),('f',3)]:
        for j,v in aggs[name].items():p[j]+=fac*v
    for s,agg in [*aggs.items(),('p',p)]:
        need(all(0<=agg[j]<=aggs['one'][j] for j in parents),('old cap',s))
    need({j:v for j,v in p.items() if v}=={rep((0,0,0,0)):1},'vacancy p')
    z={old[s]:c for s,c in [('one',1),('q',-4),('o',1),('a',1),('h',2),('f',3),('z',-1)]}
    need(any(s=='zCap' and r==z for s,r in zip(names,ineq)),'z')
    cs=groups[frozenset(('cnt','old'))]
    need((by['cnt']|{one:-1,old['q']:1}) in cs,'count subprobability')
    known.add('cnt')
    ur=next(r for r in cs if r.get(old['U']))
    need(all(tag[i]=='cnt' and 0<=Q(-a,ur[old['U']])<=1 for i,a in ur.items() if i!=old['U']),'U')
    need(set(by)==known,'family coverage')
    need(any(s=='energy' and r=={y:10000,keys['floor',]:-10000} for s,r in zip(names,ineq)),'floor')
    seen=[]
    for s,r in zip(names,ineq):
        if s!='pathmargin':continue
        need(r[y]==10000 and all((tag[j]=='sl' and c==-1) or (j in tot and c<=0) for j,c in r.items() if j!=y),'budget signs')
        seen.extend(i for i in r if tag[i]=='sl')
    need(sorted(seen)==sorted(i for i,t in enumerate(tag) if t=='sl') and len(seen)==84,'path')
    need(set(tag)==known|{'old','y','sl','floor'},'coverage')
    print('Caps verified:',len(keys),'coordinates,',len(known),'mass tables,',len(parents),'square representatives,',len({rep(w) for w in parents}),'summed orbits')
    return tag,by

def point(data,x):
    keys,eq,ineq,cost,tot,names=data
    need(len(x)==len(keys) and min(x)>=0 and all(type(v) is int for v in x),'primal sign')
    def slack(r):return sum(c*x[j] for j,c in r.items())
    n=slack(tot)
    need(n>0 and all(slack(r)==0 for r in eq),'primal equations')
    need(min(map(slack,ineq))>=0,'primal inequalities')
    return Q(x[keys['y',]],n)

def dec(q,prec=19,up=False):
    n=-((-q*10**prec)//1) if up else (q*10**prec)//1
    x=str(abs(n)).zfill(prec+1)
    return ('-' if n<0 else '')+x[:-prec]+'.'+x[-prec:]

def check(data,proof,z,bound,u,share='0',verbose=False):
    keys,eq,ineq,cost,tot,names=data
    tag,by=proof
    den,b,w=z
    need(type(den) is type(b) is int and den>0,'denominator')
    # Integer polynomial den*y - b*normalization - sum(w_i row_i).
    # Negative coefficients, including any objective deficit, need payment.
    y=keys['y',]
    r=[0]*len(keys)
    r[y]=den
    for j,c in tot.items():r[j]-=b*c
    groups=defaultdict(Counter)
    active=Counter()
    for name,m in w.items():
        i=int(name)
        need(str(i)==name and 0<=i<len(eq)+len(ineq) and type(m) is int and m!=0,'malformed dual')
        if i<len(eq):
            for j,v in eq[i].items():r[j]-=m*v
        else:
            need(m>0,'invalid inequality sign')
            g=names[i-len(eq)]
            active[g]+=1
            for j,v in ineq[i-len(eq)].items():
                r[j]-=m*v
                if verbose:groups[g][j]+=m*v
    def charge(r):
        loss=Counter({'mu':max([Q(0)]+[Q(-r[j],c) for j,c in tot.items()])})
        for j,v in enumerate(r):
            if v<0 and j not in tot:loss[tag[j]]+=(-v)*(10000 if tag[j]=='sl' else 1)
        return loss
    def refined(r):
        # Each proved probability table has its own mass bound.
        val=sum(max([Q(0)]+[Q(-r[j],c) for j,c in tab.items()]) for tab in by.values())
        val+=sum(-v*(10000 if tag[j]=='sl' else 1) for j,v in enumerate(r) if v<0 and tag[j] not in by)
        return min(Q(1),Q(b-val,den))
    loss=charge(r)
    paid=Q(sum(loss.values()),den)
    lo=min(Q(1),Q(b,den)-paid)
    # Conservative independent decimals verified by six.py.
    t=Q('.422531739649'); delta=Q('.153551738928')
    target=72*Q('.422531739650')**6
    need(0<Q(bound)<lo and t+delta*lo>Q(u) and lo>Q(share)*target,'floor')
    print('Weights',len(w),'raw >=',dec(Q(b,den)),'loss <=',dec(paid,up=True))
    print('  y >=',dec(lo),'u >=',dec(t+delta*lo,13),'coverage >=',dec(lo/target,13))
    print('  one maximum per mass table gives y >=',dec(refined(r)))
    if verbose:
        print('  residual costs by family (approx.)',[(s,'%.6g'%Q(v,den)) for s,v in sorted(loss.items()) if v])
        print('  old and path support',{g:v for g,v in active.items() if g.startswith(('old.', 'star','path'))})
        # Sensitivity only. Cap constraints retained even if zero weighted.
        for group in [('path','pathmargin'),('starMetric',),('old.filter','old.rot','starMetric'),
                      ('rotate','sec','projection'),('energy',),('directed',)]:
            rr=list(r)
            for g in group:
                for j,v in groups[g].items():rr[j]+=v
            result=min(Q(1),Q(b-sum(charge(rr).values()),den))
            if group[0]=='path':
                need(all(rr[i]==0 for i,f in enumerate(tag) if f=='sl'),'unused path variables')
                need(result>Q(bound) and t+delta*result>Q(u) and result>Q(share)*target,'path-free')
                print('  no path terms or caps, y >=',dec(result),'u >=',dec(t+delta*result,15),'coverage >=',dec(result/target,15))
            else:
                print('  zeroed weights',group,'unrefined y >=',dec(result,12))
    return lo,paid,refined(r)

def extra_cuts(matrices,x):
    more=[]
    for idx,(tag,A) in enumerate(matrices):
        for i in range(len(A)):
            for j in range(i):
                need(A[i][j]==A[j][i],'asymmetric Gram')
                a,b,c=(x[k] for k in (A[i][i],A[j][i],A[j][j]))
                if b*b>a*c:
                    need(min(a,b,c)>0,'zero at violated minor')
                    v=[0]*len(A)
                    g=gcd(a,b)
                    v[i],v[j]=b//g,-a//g
                    more.append(['M',idx,v])
    return more

def main(root):
    sys.path.insert(0,str(root/'src'))
    import law,cuts
    prior=root/'adjacent'
    joint=prior/'joint'
    for name in ('model.py','mixed.py','constants.py','forms.txt','extra.txt'):
        need((prior/'src'/name).read_bytes()==(joint/name).read_bytes(),name)
    for name in ['anchors.txt','witnesses.txt','rows.py','previous/system.py','previous/spectrum.py','previous/base/moments.py']:
        need((prior/'src/star'/name).read_bytes()==(joint/'star'/name).read_bytes(),name)
    d=law.emit()
    need(tuple(map(len,d[:3]))==(3457,689,14080),'Joint shape')
    print('Joint')
    cap=caps(d)
    lo,_,_=check(d,cap,read(joint/'dual.json'),'.30821998','.46985945')
    hi=point(d,read(joint/'repaired.json'))
    need(lo<=hi<Q('.30823531'),'Joint bracket')
    print('  finite feasible',hi)
    def reduced(withpath):
        keep=[i for i,s in enumerate(d[5]) if s.startswith('old.') or s in ('oldObjective','starMetric','energy','zCap','pathmargin') or (withpath and s=='path')]
        return (*d[:2],[d[2][i] for i in keep],*d[3:5],[d[5][i] for i in keep])
    print('Joint, path ablation')
    iso=joint/'isolate'
    no=reduced(False)
    lo,_,_=check(no,caps(no),read(iso/'dual.json'),'.29835070','0')
    hi=point(reduced(True),read(iso/'repaired.json'))
    need(lo<=hi<Q('.2983531') and hi-lo<Q('.00000239'),'path ablation')
    a=law.prior()
    need(tuple(map(len,a[:3]))==(7586,2374,31358),'Adjacent shape')
    need(all(a[i][:len(d[i])]==d[i] for i in (1,2,5)) and a[3:5]==d[3:5] and all(a[0][k]==j for k,j in d[0].items()),'Joint prefix')
    print('Adjacent')
    prev=prior/'results/bgcshrpwf'
    lo,_,_=check(a,caps(a),read(prev/'dual.json'),'.31442634','.47081245','.7674')
    hi=point(a,read(prev/'point.json'))
    need(lo<=hi<Q('.31443952') and hi-lo<Q('.00001318'),'Adjacent bracket')
    print('  finite feasible',hi,'strong',point(a,read(prev/'strong.json')))
    results=root/'results'
    v,x=read(results/'directions.json'),read(results/'point.json')
    build=lambda extra:law.build('RJ7xVDCU',a,None,extra)
    d=build(v)
    need(tuple(map(len,d[:3]))==(39934,11442,43620),'Signed shape')
    need(all(d[i][:len(a[i])]==a[i] for i in (1,2,5)) and d[3:5]==a[3:5] and all(d[0][k]==j for k,j in a[0].items()),'Adjacent prefix')
    print('Signed, initial')
    proof=caps(d)
    lo,paid,enh=check(d,proof,read(results/'dual.json'),'.31551384','.47097943','.77006',True)
    hi=point(d,x)
    need(lo<=enh<=hi<Q('.31559') and hi-lo<Q('.00007616') and paid<Q('1.877e-8'),'first bracket')
    print('  finite feasible',hi)
    z=extra_cuts(cuts.configs(d[0]),x)
    e=build(v+z)
    need(tuple(map(len,e[:3]))==(39934,11442,44633) and len(z)==1066,'sweep shape')
    def multiset(data):return Counter((label,tuple(sorted(r.items()))) for label,r in zip(data[5],data[2]))
    a,b=multiset(d),multiset(e)
    need(all(d[i]==e[i] for i in (0,1,3,4)) and not(a-b) and sum((b-a).values())==1013,'containment')
    need(all(sum(x[j]*v for j,v in rr)<0 for name,rr in b-a),'nonseparating cut')
    print('Signed, sweep')
    new,cost,enh2=check(e,proof,read(results/'sweep.json'),'.31551656','.47097985','.77007',True)
    need(cost<Q('2.197e-8') and new>lo and enh2>=new,'sweep')
    print('PASS')

if __name__=='__main__':
    main(Path(sys.argv[1] if len(sys.argv)>1 else 'archive').resolve())
