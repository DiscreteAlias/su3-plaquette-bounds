"""Rational square relaxation. All local probabilities unrestricted."""
import itertools as it


from math import comb
from fractions import Fraction as F
from collections import Counter,defaultdict
Z=range(7)
L=[(0,0),(1,0),(0,1),(2,0),(0,2),(1,1),None]
bar=[0,2,1,4,3,5,6]
Fused=[[1],[2,3],[0,5],[5,6],[2,6],[1,4,6],[3,4,5,6]]
E=[0,10000,10000,20921,20921,19436,29921]
arms=list(it.combinations_with_replacement(Z,2))
def orbit(word): # e, a, c, b
    return min(w[i:]+w[:i] for v in [word,tuple(bar[x] for x in word)] for w in (v,v[::-1]) for i in range(4))
def flips(e,c,a,b):
    return min((x,y,*sorted((p,q))) for x,y,p,q in [(e,c,a,b),(bar[e],bar[c],bar[a],bar[b])])
def emit(steps=7,kv=True):
    # q table: e,c are the mark and its opposite in cyclic orientation; a,b legs.
    # k=vacant opposite count on the other three wings
    ks=range(4 if kv else 1)
    keys={}
    def index(e,c,a,b,k):
        code=(*flips(e,c,a,b),k)
        if code not in keys:keys[code]=len(keys)
        return keys[code]
    def val(e,c,a,b,k):
        return {index(e,c,a,b,k):1}
    def add(*u):
        out=defaultdict(int)
        for d in u:
            for j,w in d.items():out[j]+=w
        return {j:w for j,w in out.items() if w}
    def m(u,s=1):return {j:i*s for j,i in u.items() if i*s}
    def neg(u):return m(u,-1)
    def S(es=Z,cs=Z,as_=Z,bs=Z,kk=ks):
        return add(*(val(*x) for x in it.product(es,cs,as_,bs,kk)))
    total=S()
    energy_floor=add(*(m(S([e]),E[e]) for e in Z))
    cost={len(keys):10000}
    keys['y',]=len(keys)
    base=add(*(m(S([e]),0 if e==0 else (10000 if e<=2 else 19436)) for e in Z))
    eq=[];ub=[];names=[]
    one={len(keys):1}
    keys['old','one']=len(keys)
    eq.append(add(one,neg(total)))
    efaux={len(keys):10000}
    keys['floor',]=len(keys)
    eq.append(add(efaux,neg(energy_floor)))
    energy_floor=efaux
    def ge(d,label):
        if d:ub.append(d);names.append(label)
    ge(add(cost,neg(energy_floor)),'energy')
    word={}
    for e,a,c,b in it.product(Z,repeat=4):
        w=orbit((e,a,c,b))
        agg=S([e],[c],[a],[b])
        if w in word:
            row=add(agg,neg(word[w]))
            if row:eq.append(row)
        else:word[w]=agg
    if kv:
        for e in [0,1,3,5,6]:
            for k in range(1,4):
                eq.append(add(m(S([e],[0],kk=[k-1]),4-k),m(S([e],range(1,7),kk=[k]),-k)))
    # all disjoint classes simultaneously, plus same leg condition in other bins
    for group in [[[0]],[[0],[1],[2],[3],[4],[5],[6]],[[0],[1,2],[3,4,5,6]],[Z]]:
        sls=[]
        for G in group:
            for c in Z:
                sl=len(keys)
                keys['sl',sl]=sl
                sls.append({sl:1})
                for gain,pen in [(121500,500),(151500,500),(200000,860)]:
                    ge(add({sl:1},m(S([0],[c],G,G),-gain),m(S([1,2],[c],G,G),pen*10000)), 'path')
        ge(add(cost,neg(base),neg(add(*sls))),'pathmargin')
    # bottom sector flip and all spectator disjoint classes
    for k in ks:
        for target,weight in [(1,5121516),(3,22740),(5,116800)]:
            ge(add(m(val(target,target,target,target,k),10**8),m(val(0,0,0,0,k),-weight)),'loop')
    if steps>=1:
        # directed geometric floor for d<=2
        # all c simultaneously, do not combine overlapping target supports
        cs0=[[0],[1],[2],[3],[4],[5],[0,1,2,3,4,5],[0,1,2],[1,2],[0,2],[0,1]]
        for k in ks:
            for cs in cs0:
                for leg in [[0],[1],[2],[1,2],[0,1],[0,2],[0,1,2],list(range(6))]:
                    dst=lambda G: sorted(set(i for j in G for i in Fused[j]))
                    # upper ratio and mean bounds, scaled by 100000 for directed p
                    R=[236669,310773,260405,387827,281564,336025]
                    M=[236669,240516,236170,252701,240001,244652]
                    from math import isqrt
                    W=[isqrt(r*h)+1 for r,h in zip(R,M)]
                    def wt(c,a,b):
                        return 9*42253**3*10**6//(R[c]*W[a]*W[b])
                    rhs=add(*(m(val(0,c,a,b,k),-wt(c,a,b)) for a,b,c in it.product(leg,leg,cs)))
                    ge(add(m(S([1],dst(cs),dst(leg),dst(leg),[k]),10**6),rhs),'directed')
    if steps>=2:
        # at e,c input set, free leg vacancy and fixed k. use 3t^2 and split channels
        for k in ks:
            for e,c in it.product(range(3),repeat=2):
                def channels(r):
                    # coefficient upper bounds on pi_RJ lambda_R/lambda_J
                    return [{1:236669},{2:33334,3:207182},{0:4695,5:231500}][r]
                for s100 in [4,10,17,23,29,36,43,50,60,70,78,84,90,95,99]:
                    s=F(s100,100)
                    # (3t^2)^2 p00 <= sum a_J b_K/z_JK P(J,K,1,1)
                    def pi(r):
                        if r==0:return {1:1}
                        return {j:t for j,t in zip(channels(r),[s,1-s])}
                    rhs={index(e,c,0,0,k):-286800}
                    for j,aj in channels(e).items():
                        for l,al in channels(c).items():
                            rhs=add(rhs,m(val(j,l,1,1,k),int(aj*al*F(1,10000)/pi(e)[j]/pi(c)[l])+1))
                    ge(rhs,'occupied')
    if steps>=3:
        for k in ks:
            # reflection PSD necessary tests, opposite marks constrained
            for e,c in it.product(Z,repeat=2):
                if (e,c)>(bar[e],bar[c]):continue
                for g1,g2 in [([0],list(range(1,7))),([0],[1]),([0],[2]),([0],[5]),([0],[3]),([0],[4]),([1],[2]),([1],[3]),([2],[4]),([1],[5]),([2],[5])]:
                    aa=S([e],[c],g1,g1,[k]);ab=S([e],[c],g1,g2,[k]);bb=S([e],[c],g2,g2,[k])
                    for z in [1,4,8,12,16,25,40,65,100,175]:
                        ge(add(m(aa,z*z),m(ab,-200*z),m(bb,10000)),'legPSD')
    if steps>=4:
        # axis swap estimate for sources e=c=0. leg energies average to g_a.
        # m^2 <= [5.61,5.8,5.8,6.4,6.4,6.0,10] controlling tail separately
        for k in ks:
            for alpha in [65,75,80,85,90,95,100]:
                src=add(*(m(S([0],[0],[a],Z,[k]), 
                        -2*alpha*(42253*10000+15355*E[a])
                        +alpha**2*10000*[561,580,580,640,640,600,1000][a])
                        for a in range(6)))
                ge(add(m(S([1],[1],Z,Z,[k]), 10**9*623),src,m(one,100)),'rotate')
    if steps>=6:
        # precise axis projection gain e=F,c=0, opp flip and J in {6,8}
        # Input e,c or c,e ; λ_J/λ_R t (d_J/d_R)^2.
        # Replace r_a m_b by (r_a²+m_b²)/2
        for k in ks:
            for R,J,coeff in [(1,3,543),(2,5,1150)]:
                for e,c,j,l in [(R,0,J,1),(0,R,1,J)]:
                    for q in [40,50,60,65,70,75]:
                        # r² average for each leg times α², intercept min
                        rmax=[2367,3108,3108,3879,3879,3361,0]
                        mmax=[2367,2406,2406,2528,2528,2447,0]
                        highpen=F(8,100)
                        def low(a):
                            if a==6:return -highpen
                            r=rmax[a];mm=mmax[a]
                            return F(2*q,r)-F(q*q*(r*r+mm*mm),2*10**12)
                        r=add(*(m(S([e],[c],[a],Z,[k]),-((low(a)*coeff*10**6)//1)) for a in Z))
                        ge(add(m(S([j],[l],Z,Z,[k]),10**9),r,one,m(add(cost,neg(energy_floor)),10000)),'projection')
    if steps>=7:
        # Center unweighted occupied. One parallel link vacant, other R.
        # y != source. For directed 3, c->K in 3xR.
        # sum lambda_R/lambda_K P(target) >= t*(3E u)^2/E L.
        # conservative max and min over both orientations.
        for k in ks:
            for R in range(1,6):
                rr=[2367,3108,3108,3879,3879,3361]
                mm=[2367,2406,2406,2528,2528,2447]
                from math import floor
                for flip in [True,False]:
                    # 3 x R possible output j
                    def pp(u,v,a):
                        return S([u],[v],[a],Z,[k]) if not flip else S([v],[u],[a],Z,[k])
                    ox=[{1:2367},{2:1000,3:3108},{0:423,5:2605},{5:838,6:3879},{2:322,6:2816},{1:385,4:1194,6:3361}][R]
                    outs=add(*(m(add(*(pp(1,j,a) for a in Z)),w*10**6) for j,w in ox.items()))
                    for z in (42,55,65,75,87):
                        us=[1267,1643,1643,2020,2020,2162,1267]
                        def price(a):
                            if a==6: return -10**8
                            return floor(422530000*(F(6*z*us[a],10**6)-F(9*z*z*(mm[a]**2+rr[a]**2),2*10**12)))
                        src=add(*(m(pp(0,R,a),-price(a)) for a in Z))
                        ge(add(outs,src,one,m(add(cost,neg(energy_floor)),50000)),'sec')
    # Attached Star model. Its public order uses the seven wing counts
    # N,A,C,Ko,Ka,K3,KH. Split KH by whether the unique high is on a leg.
    import sys
    from pathlib import Path
    D=Path(__file__).resolve().parent/'star'
    sys.path.insert(0,str(D))
    import rows as st
    def variable(name):
        keys[name]=idx=len(keys)
        return {idx:1}
    labels=st.names[:13]
    main=[one]+[variable(('old',s)) for s in labels[1:]]
    finer=list(st.counts(4,8))
    full=[variable(('cnt',g)) for g in finer]
    sums=[add(*(d for g,d in zip(finer,full) if g[:6]+(g[6]+g[7],)==t)) for t in st.grid]
    coords=main+sums
    def lift(row):
        return add(*(m(u,c) for u,c in zip(coords,row) if c))
    def fix(j,row):
        eq.append(add(main[j],neg(row)))
    fix(1,S(range(1,7)))
    fix(7,S(range(3,7)))
    fix(2,m(S(range(1,7),range(1,7),[0],[0]),2))
    fix(3,m(S(range(1,7),[0],range(1,7),[0]),4))
    fix(4,m(S([0],range(1,7),range(1,7),range(1,7)),4))
    fix(5,S(range(1,7),range(1,7),range(1,7),range(1,7)))
    fix(9,m(S([1,2],[0],[0],[0]),4))
    fix(10,m(S([2],[1],[1],[1]),8))
    fix(11,m(S([3,5],[1],[1],[1]),8))
    fix(12,m(S([0],[1],[1],[1]),8))
    fix(6,add(*(m(u,F(g[0]*(g[0]-1),12)) for g,u in zip(finer,full))))
    ge(add(lift(st.p),neg(main[8])),'zCap')
    def wing(c,a,b):
        n=sum(bool(x) for x in (a,b,c))
        if n==0:return 0
        if n==1:
            if max(c,a,b)>=3:return 6 if c==0 else 7
            return 1 if c==0 else 2
        if n==2:return 3 if c==0 else 4
        return 5
    def occupied(g):return g[0]+g[1]+g[3]+g[6]
    for w in range(8):
        for k in ks:
            tar=add(*(val(0,c,a,b,k) for c,a,b in it.product(Z,repeat=3) if wing(c,a,b)==w))
            pay=add(*(m(u,g[w]) for g,u in zip(finer,full) if occupied(g)==k+int(w in (0,1,3,6))))
            eq.append(add(m(tar,4),neg(pay)))
    row,prior_charge,W=st.system(F(6),F(6),True)
    # This also enforces the old eight equations, implied by the new ones.
    for r in st.eqs:eq.append(lift(r))
    ge(add(m(cost,F(1,10000)),neg(lift(prior_charge))),'oldObjective')
    seed=set()
    for line in (D/'anchors.txt').read_text().splitlines():
        seed.update(line.split()[1:])
    seed.update('p s hi circ coh rate:1/3'.split())
    seed.update((D/'witnesses.txt').read_text().splitlines()[-1].split()[2::2])
    A_FF=m(S([1,2],[0],[1,2],[0]),4)
    O_FF=m(S([1,2],[1,2],[0],[0]),2)
    seed.update((D.parent/'extra.txt').read_text().split())
    for name in sorted(seed):
        if name.startswith('eq'):continue
        oldline=lift(row(name))
        tag=name.split(':')[0]
        ge(oldline,'old.'+tag)
        if tag=='star':
            x,y,z=map(F,name.split(':')[1:4])
            budget=4*st.Q-st.s+st.sigma-st.fh-4*F('.001537')*st.p
            sub=2*y*st.a+2*z*st.o+2*max(0,-y,-z)*budget
            ge(add(oldline,neg(lift(sub)),m(A_FF,2*y),m(O_FF,2*z)),'starMetric')
    for j in range(16,34):
        gamma=F(j,20)
        ge(add(m(S([1],[1],[1],[1]),2),neg(lift(F('.10243032')*((2*gamma-gamma**2)*st.p+2*gamma*F('.3634')*st.z)))),'circulation')
    for k in ks:
        source=S([1,2],[0],[0],[0],[k])
        for km in [1,3]:
            for b in [0,F(3,2)]:
                L=F('.0404');H=F('.0673');sig=F('.0318')
                ge(add(m(S([2],[1],[1],[1],[k]),2),m(S([3,5],[1],[1],[1],[k]),2*km),m(S([0],[1],[1],[1],[k]),2*b),m(source,-(L+km*H+b*sig))),'conditionalFilter')
    # A randomly distinguished other opposite, with specified label.
    # See the argument by counting ordered choices in the note.
    for k in range(3):
        for j in [2,3,4,5,6]:
            ge(add(m(S([1],[j],Z,Z,[k]),(3-k)*10**9),m(S([0],[j],Z,Z,[k+1]),-(k+1)*51200000),m(one,3)),'tag')
    # Histogram of all four parallel neighbours. 0,3,bar3,higher.
    # These counts concern cyclic orientations, with the mark always forward.
    classes=[[0],[1],[2],[3,4,5,6]]
    hist=list(st.counts(4,4))
    hs={(e,g):variable(('hist',e,g)) for e in [0,1,2,5] for g in hist}
    for e in [0,1,2,5]:
        for j,t in enumerate(classes):
            for k in ks:
                targets=[m(hs[e,g],g[j]) for g in hist if g[0]==k+int(j==0)]
                eq.append(add(m(S(classes[e if e<3 else 3],t,Z,Z,[k]),4),neg(add(*targets))))
        for g in hist:
            h=(g[0],g[2],g[1],g[3])
            if (e,g)<(bar[e],h):eq.append(add(hs[e,g],neg(hs[bar[e],h])))
    for g in hist:
        if not g[0]:continue
        target=(g[0]-1,g[1]+1,g[2],g[3])
        ge(add(m(hs[1,target],target[1]*10**9),m(hs[0,g],-51200000*g[0]),m(one,4)),'colourHist')
    # Requiring a sole occupied opposite in one spectator, with both legs
    # vacant. Average over the remaining choices of the inserted wing.
    for k in range(3):
        for j in [1,2,3,4,5,6]:
            miss=add(S([0],[0],[6],Z,[k]),S([0],[0],range(6),[6],[k]))
            ge(add(m(S([1],[j],[0],[0],[k]),(3-k)*10000),m(S([0],[j],[0],[0],[k+1]),-(k+1)*449),m(miss,3*449)),'tagVac')
    # Reflection bisecting the mark. Coefficients (t_i) on each leg
    # paired with the same coefficient on its partner. Vacant mark.
    # Average products separately depending on whether c is vacant.
    for n in range(5):
        for l,r in [(1,1),(1,0),(0,1),(-1,1),(1,-1),(-1,-1),(2,1),(1,2),(0,0)]:
            for a in [-3,-2,-1,1,2]:
                def phi(g):
                    i,j,k,ko,ka,k3,h1,h2=g
                    return a**(2*(i+k+h2))*(l*a)**(j+h1)*(r*a)**ka*l**(2*ko)*r**(2*k3)
                ge(add(*(m(u,phi(g)) for g,u in zip(finer,full) if occupied(g)==n)),'jointPSD')
        for a in [-3,-1,0,1,2,3,4]:
            # At vacant c, use a signed weight -a on vacant legs and
            # weight 1 on occupied ones. On c!=0 leave both sides free.
            ge(add(*(m(u,(-a)**(2*g[0]+g[1]+g[6])) for g,u in zip(finer,full) if occupied(g)==n)),'jointPSD')
    # Conditional one-square PSD on a designated other vacant wing,
    # using up to all three other wings. Two-leg indicators.
    for k in range(4):
        for j in range(4-k):
            # of the other three wings, j fixed nonvacant opposite links
            # and k completely vacant wings. remaining opposites free.
            for c0 in [0,1]:
                for a in [0,1,2,3,5,8,12,20,30,50]:
                    def terms(g):
                        n=occupied(g)
                        weights=[a*a,-10*a,a*a,100,-10*a,100,-10*a,a*a]
                        z=0
                        for typ in range(8):
                            if not g[typ] or int(typ in [0,1,3,6])!=c0:continue
                            z+=g[typ]*weights[typ]*comb(g[0]-int(typ==0),k)*comb(4-n-(1-c0),j)
                        return z
                    ge(add(*(m(u,terms(g)) for g,u in zip(finer,full))),'priorPSD')
    for line in (D.parent/'forms.txt').read_text().splitlines():
        e,c,k,*vec=map(int,line.split())
        if e not in Z or c not in Z or k not in ks or len(vec)!=7:raise ArithmeticError('direction')
        ge(add(*(m(val(e,c,a,b,k),vec[a]*vec[b]) for a,b in it.product(Z,repeat=2))),'legGram')
    # Product test across all four legs on one side. Condition on the
    # number n of vacant parallel edges. A vacant leg takes the first
    # weight, any other leg the second. Different values at c=0 and c!=0.
    for n in range(5):
        weights=[(0,1),(-1,8),(-1,5),(-1,3),(-1,2),(-2,3),(-3,4),(-1,1),(-3,2),(-2,1),(-3,1),(-5,1),(1,1),(1,2),(2,1),(1,0)]
        for (t,u),(a,b) in it.product(weights,repeat=2):
            def poly(g):
                i=2*g[0]+g[1]+g[6]
                j=2*(g[2]+g[7])+g[4]
                return t**i*u**(2*n-i)*a**j*b**(8-2*n-j)
            ge(add(*(m(v,poly(g)) for g,v in zip(finer,full) if occupied(g)==n)),'product')
    def integers(row):
        from math import lcm
        d=lcm(*(z.denominator for z in row.values()))
        return {j:int(v*d) for j,v in row.items()}
    def dedup(rs,nn):
        seen=set()
        for d,t in zip(rs,nn):
            k=tuple(sorted(d.items()))
            if k in seen:continue
            seen.add(k)
            yield d,t
    eq=[integers(r) for r,t in dedup(eq,range(len(eq)))]
    ub,names=zip(*dedup(ub,names))
    return keys,eq,[integers(row) for row in ub],cost,total,list(names)
