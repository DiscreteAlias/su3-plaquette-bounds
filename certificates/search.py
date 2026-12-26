"""Optional numerical feasibility search, starting from one of the exact witnesses.
All final checks of a proposed point act on the repaired integer vector.
"""
from optimize import model
from proof import *
from sevenforms import matrices,sevenpd
from explore import linear,dump
from continuous import beta_weights
from math import sqrt
from scipy.sparse import csr_matrix
import argparse
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as la, sys,time,os
def qmat(rows,n):
    b=[];v=[];ptr=[0]
    for r in rows:
        for j,x in r.items():b.append(j);v.append(float(x))
        ptr.append(len(b))
    return sp.csr_matrix((v,b,ptr),shape=(len(rows),n))
def norm(R):return np.sqrt(np.asarray(R.multiply(R).sum(axis=1)).ravel())
def scale(A,d):return A.multiply(d[None,:]).tocsr()
def scaley(A,d):return A.multiply(d[:,None]).tocsr()
class Equality:
    def __init__(self,W,d):
        M=scale(W,d)
        M=scaley(M,1/np.maximum(norm(M),1e-18));self.M=M;self.Mt=M.T.tocsr()
        P=M@self.Mt
        self.h=la.splu((P+3.e-12*sp.eye(P.shape[0])).tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0)
        print('factor',self.h.nnz,flush=True)
    def apply(self,x):return x-self.Mt@self.h.solve(self.M@x)
class Projection:
    def __init__(self,v,tags,A,field,x,d,r,lim,include=None):
        skip=np.isin(tags,['conditional6400','arm','slice','JAxial','half400','XAxial','XLeg','sevenAxial'])
        if include is None:include=np.ones(len(tags),bool)
        self.idx=idx=(~skip)&include
        n=len(x)
        V=v[idx]
        # Row normalization and block scalar normalization in rescaled coordinates.
        VD=scale(V,d)
        u=norm(VD)
        uc=1/np.maximum(u,1e-20)
        self.si=uc
        count=1710*16;T=count+246*49
        am=scale(A,d)
        an=norm(am)
        base=np.r_[np.repeat(np.sqrt((an[:count].reshape(-1,16)**2).mean(axis=1)),16),np.repeat(np.sqrt((an[count:T].reshape(-1,49)**2).mean(axis=1)),49),np.repeat(np.sqrt((an[T:].reshape(-1,256)**2).mean(axis=1)),256)]
        sc=r/np.maximum(base,1e-12)
        self.sc=sc
        self.g1=lim;self.g2=lim*2;self.g3=lim*2
        D=np.r_[np.tile(np.eye(4).ravel(),1710),np.tile(np.eye(7).ravel(),246),np.tile(np.eye(16).ravel(),34)]
        lb=np.maximum(2e-12,np.minimum(d*2.e-4,lim))
        lc=lim*2
        self.K=sp.vstack([scaley(VD,uc),scaley(am,sc)],format='csr')
        self.Kt=self.K.T.tocsr()
        self.f=np.r_[(V@x-self.g1)*uc,(A@x-lc*D)*sc]
        self.diagonal=(d>0)*.85
        self.bias=np.divide((x-lb)*.85,d,out=np.zeros_like(x),where=d>0)
        self.u=V.shape[0];self.end=self.u+count;self.p7=self.u+T
        self.vtags=tags[idx]
    def observe(self,s):
        res=np.zeros_like(s)
        a=(self.K@s+self.f)
        w1=a[:self.u]/self.si
        w2=a[self.u:]/self.sc
        t2=np.linalg.eigvalsh(w2[:1710*16].reshape(-1,4,4))
        t7=np.linalg.eigvalsh(w2[1710*16:1710*16+246*49].reshape(-1,7,7))
        t3=np.linalg.eigvalsh(w2[1710*16+246*49:].reshape(-1,16,16))
        return [('%d/%.1g'%(np.sum(t<0),t.min()))for t in [w1,t2[:34],t2[34:],t7,t3]],Counter(self.vtags[w1<0]).most_common(6)
    def step(self,z,r,x):
        y=z-(self.K@x+self.f)
        np.maximum(y[:self.u],0,out=y[:self.u])
        for lo,hi,n in [(self.u,self.end,4),(self.end,self.p7,7),(self.p7,len(y),16)]:
            A=y[lo:hi].reshape(-1,n,n)
            w,v=np.linalg.eigh(A)
            np.maximum(w,0,out=w)
            A[:]=(v*w[:,None,:])@v.transpose(0,2,1)
        return y,np.maximum(r-self.diagonal*x-self.bias,0)
    def lipschitz(self,P):
        x=P.apply(np.random.default_rng(4).normal(size=self.K.shape[1]))
        d2=self.diagonal**2
        for j in range(15):
            x/=np.linalg.norm(x)
            y=self.K@x
            L=y@y+x@(x*d2)
            x=P.apply(self.Kt@y+x*d2)
        return L
def arr(U,n):
    a=[0];b=[];c=[]
    for d in U:
        m=max(map(abs,d.values()))
        for k,v in d.items():b.append(k);c.append(v/m)
        a.append(len(b))
    return csr_matrix((c,b,a),shape=(len(U),n))
def sep(data,x,allinputs):
    tab,M,hist=data
    out=[];seen=set()
    def addif(r,tag,margin):
        a=max(map(abs,r.values()))
        v=dot(r,x)/a
        if v<margin:
            w=tuple(sorted((int(j),round(v/a,13))for j,v in r.items() if v))
            if w not in seen:out.append(({j:v/a for j,v in r.items() if v},tag));seen.add(w)
    for tag,T in tab.items():
        end=400 if tag=='J' else 16
        for z,info in enumerate(T if allinputs else T[:end]):
            i,j,p,f,h,o,targets=info
            F1=sum(v*x[j]for j,v in f.items());H1=dot(h,x);O1=dot(o,x)
            P=x[p]
            if P<=0:continue
            for kind in range(4 if i==j==0 else 2):
                a,b=map(float,coef[kind])
                if a:
                    low=0.;high=1.
                    for _ in range(24):
                        k=(low+high)/2
                        if F1+b*b/(b+(a-b)*k)**2*H1>.25*(1/(1-k)**2-1)*O1:low=k
                        else:high=k
                    k=low
                    c1,c2,c3=a*k,a*b*k/(b+(a-b)*k),-a*k*k/(4*(1-k))
                else:
                    k=max(0,min(.9999999,1-sqrt(max(0,O1)/max(4*H1,1.e-16))))
                    c1,c2,c3=0,k,-k/(4*(1-k))
                g=Counter()
                for l,t in ((f,c1),(h,c2),(o,c3)):
                    for j1,w in l.items():g[j1]+=t*w
                if i==j==0:
                    m=hist[tag,z]
                    new=Counter()
                    for c,l in zip((a,b),m):
                        for t,v in l.items():new[t]+=c*v
                    r=new.copy();r.subtract(g)
                    if tag=='J':addif(r,'support'+str(kind),1e-11)
                    g=new
                if kind>=2:continue
                ref=[info]+([T[conjugate(tag,z)]] if kind else [])
                w=1.0711986
                r=Counter({p:-w})
                for t,v in g.items():r[t]-=w*v
                for tt in ref:
                    for (j1,v),b1 in zip(tt[-1],beta_weights(*tt[:2])):
                        alpha=float(b1)
                        t=sqrt(alpha*max(x[j1],1.e-13)/P)
                        r[p]+=t/(1+kind)
                        r[j1]+=alpha/t/(1+kind)
                addif(r,tag+'real'+str(kind),3.e-12)
    return out
def findshares(tag,x,pr,data,mode,iterations=120):
    n=4 if tag=='J' else 7
    groups=[[0],[1,2],[3,6],[4,5,7,8]] if n==4 else [list(range(36))]
    acts=[a for aa,tt in pr for a in aa]
    P=np.maximum(1e-14,x[np.array([q[0]for q in acts])]).reshape(len(pr),-1)
    T=np.maximum(1e-14,x[np.array([tt for aa,tt in pr])])
    F0=np.maximum(0,x[np.array([q[1]for q in acts])])
    S,H=F0[:,:2].sum(axis=1),F0[:,2:].sum(axis=1)
    o=np.maximum(1e-15,[dot(q[2],x) for q in acts])
    a,b=map(float,coef[0])
    lo=S*0;hi=lo+1
    for _ in range(32):
        k=(lo+hi)*.5
        good=4*(1-k)**2*(S+(b/(b+(a-b)*k))**2*H)>(1-(1-k)**2)*o
        lo[good]=k[good];hi[~good]=k[~good]
    k=lo
    c1,c2,c3=a*k,a*b*k/(b+(a-b)*k),-a*k*k/(4*(1-k))
    G=(c1*S+c2*H+c3*o).reshape(P.shape)
    for z in range(len(pr)):G[z,0]=dot(capexpr(data[2],tag,z,0),x)
    const=3*float(T_HI)**2
    D=const*(P+G*mode)
    W=np.array([[float(r.get(v,0))for v in range(n*n)]for r in exact_costs(tag)])
    shares=np.zeros((len(pr),P.shape[1],n*n))
    violations=[];ratios=[]
    for ids in groups:
        idx=np.flatnonzero(W[ids].sum(axis=0)>0)
        m=W[ids][:,idx]
        p=P[:,ids];t=T[:,idx];d=D[:,ids]
        h=np.ones_like(p);best=h[:,0]*0
        hh=h.copy()
        for it in range(iterations):
            price=np.sqrt(((p*h*h)@m)/t)
            amount=h*p*((1/price)@m.T)
            r=amount/d
            mn=r.min(axis=1)
            wins=mn>best
            best[wins]=mn[wins];hh[wins]=h[wins]
            h=h/r
            h=np.maximum(1e-29,h/h.max(axis=1)[:,None])
            if (mn>1+1e-8).all():break
        vals=hh[:,:,None]**2*p[:,:,None]*m[None,:,:]
        parts=vals/vals.sum(axis=1)[:,None,:]
        for ii,ind in enumerate(ids):shares[:,ind,idx]=parts[:,ii,:]
        ratios.extend(best)
        price=np.sqrt(((p*h*h)@m)/t)
        rate=(1/price)@m.T
        h=d/(p*rate)
        diff=(d*h).sum(axis=1)-(price*t).sum(axis=1)
        for z in np.flatnonzero(best<1.000000015):
            w=Counter()
            for l,j in enumerate(idx):w[pr[z][1][j]]+=price[z,l]
            for j0,j in enumerate(ids):
                amp=h[z,j0];p1,sg,oc=pr[z][0][j]
                w[p1]+=amp*amp*rate[z,j0]-2*const*amp
                if mode:
                    u=-2*const*amp
                    if j==0:
                        for col,v in capexpr(data[2],tag,z,0).items():w[col]+=u*float(v)
                    else:
                        ix=z*P.shape[1]+j
                        for l,col in enumerate(sg):w[col]+=u*(c1 if l<2 else c2)[ix]
                        for col,v in oc.items():w[col]+=u*c3[ix]*v
            scale=max(map(abs,w.values()))
            if dot(w,x)/scale<1e-12:violations.append({int(j):v/scale for j,v in w.items() if v})
    print('alloc',mode,tag,'failed',sum(s<=1 for s in ratios),'cuts',len(violations),'min ratio',float(min(ratios)),flush=True)
    return shares,violations
def propose(x,prof,data,mode=1,nit=150,output=False):
    rules=[];certs={}
    for tag,pr in prof.items():
        shares,cuts=findshares(tag,x,pr,data,mode,nit if tag=='J' else 5000)
        rules+=cuts
        if output:
            tab=exact_costs(tag)
            certs[tag]=[[[int(1e24*(1-1.e-13)*s[j]) for j in sorted(row)]for row,s in zip(tab,ev)]for ev in shares]
    return rules,certs

def generate(cli):
    _,d,B,mats,ms,data,y0,sel,proof=model(5)
    y=cli.y
    phase=int(cli.start!='standard5')
    channel=2
    ex=cli.exponent
    margin=cli.margin
    n=len(d[0])
    V=arr(d[2],n);W=arr(d[1]+[d[4]],n)
    tags=np.array(d[5])
    var=['mu']*n
    for key,i in d[0].items():
        if isinstance(key[0],str):var[i]=key[0]
    field=np.array(var)
    atlas4,rep=atlas(d[0])
    ip=np.array(atlas4)[rep]
    prof={tag:[info(d[0],tag,z) for z in range(count)] for tag,count in [('J',400),('seven',16)]}
    seven={}
    for idx,L in matrices(d):seven.setdefault(L[0][0],L)
    M=np.array(list(seven.values()))
    assert M.shape==(246,7,7)
    rows4=[r for C in mats for row in C for r in row]+[{int(j):1}for j in ip.flat]
    rows7=[{int(j):1}for j in M.flat]
    rows16=[{39934+j:v for j,v in r.items()} for C in B.values() for row in C for r in row]
    A=qmat(rows4+rows7+rows16,n)
    base=unpack(stash/(cli.start+'.gz'))
    denom=dot(d[4],base)
    x=np.array([j/denom for j in base])
    assert d[0]['y',]==2888
    x[2888]=y
    fake=(field=='faces')&(x>.4)
    m=np.abs(x);m[fake]=abs(m[fake]-.5)
    dscale=np.maximum(m,8e-8)**ex
    dscale[field=='sl']=3.
    dscale[[2888,2889]]=0
    dscale[field=="faces"]=.006
    P=Equality(W,dscale)
    v=np.zeros(len(x));clock=time.time()
    held=np.zeros(len(tags),bool)
    for epoch in range(cli.epochs):
        ref=x+v*dscale
        th=([.002,.0003,.00005,.00001,.000004,.0000007,.0000002][min(6,epoch)] if phase else [.00012,.00006,.00003,.00001,.000002][min(epoch,4)])
        new=sep(data,ref,channel==2)if channel and (epoch or not phase) else []
        new=[r for r,g in new if sum(v1*ref[j]for j,v1 in r.items())<1e-12]
        ours=propose(ref,prof,data,1,100)[0] if cli.allocate else []
        new+=ours
        if new:
            U=qmat(new,len(x)); V=sp.vstack((V,U),format='csr')
            tags=np.r_[tags,np.array(['more']*len(new))]
        sel=(V@ref)<np.maximum(th*norm(scale(V,dscale)),4*margin)
        held=np.pad(held,(0,len(sel)-len(held)))
        held|=(V@ref < 1.6*margin)
        C=Projection(V,tags,A,field,x,dscale,.95,margin,sel|held)
        L=C.lipschitz(P)
        gamma=1.12/L
        z=0.;r=0.;u=v
        print('phase',epoch,C.K.shape,C.K.nnz,'L',L,'gamma',gamma,'extra',len(new),flush=True)
        prev=v
        for it in range(1400 if phase and epoch==0 else 500):
            a,b=C.step(z,r,u)
            t=C.Kt@a+C.diagonal*b
            # Extrapolate in the scaled equality subspace.
            v0=v;v=v+P.apply(t)*gamma
            u=2*v-v0
            z,r=a,b
            if it%100==99:
                v=P.apply(v)
                current=x+v*dscale
                g=V@current
                w,h=C.observe(v)
                print('step',it+1,round(time.time()-clock,1),'eq %.1g'%max(abs((W@current)[:-1])),'x',sum(current<0),'%.2g'%min(current),'ineq',sum(g<0),'%.2g'%min(g),w,'dz %.1g'%np.linalg.norm(z),'ymu',round(current[2890],6),flush=True)
                if not np.all(np.isfinite(v)) or max(abs(v))>10:return
                if min(current)>1.e-11 and min(g)>1.e-11 and np.linalg.norm(z)<1.e-6:break
        current=x+v*dscale
        g=V@current
        if min(current)>1.e-12 and min(g)>1.e-12:
            R=A@current
            lo=min(np.linalg.eigvalsh(R[:1710*16].reshape(-1,4,4)).min(),np.linalg.eigvalsh(R[1710*16+246*49:].reshape(-1,16,16)).min())
            lo=min(lo,np.linalg.eigvalsh(current[M]).min())
            if lo>1.e-12:
                new=sep(data,current,channel==2) if channel else []
                w=min([sum(v1*current[j]for j,v1 in r.items()) for r,g in new]+[1.])
                print('positive candidate',lo,'extra min',w)

                if w>1.e-12:

                    fresh,alloc=propose(current,prof,data,1,600,True) if cli.allocate else ([],None)
                    if fresh:continue
                    raw=linear.primal(d,current)
                    xx,yy=tighten(d,raw)
                    assert yy==testax(d,B,mats,ms,xx,Q(1,10**12))
                    sevenpd(d,xx)
                    legacy(d,xx)
                    continuous(data,xx,True)
                    if cli.allocate:certify_allocations(d,data,xx,alloc,1)
                    print("Certified feasible objective",yy)
                    if cli.out:
                        path=Path(cli.out)
                        if path.exists():raise FileExistsError(path)
                        dump(path,[raw,alloc])
                    return
    print('No exact point certified in the allotted epochs.')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--start',choices=['standard5','close4','full3','better'],default='standard5')
    ap.add_argument('--y',type=float,default=.355)
    ap.add_argument('--allocate',action='store_true')
    ap.add_argument('--exponent',type=float,default=.40)
    ap.add_argument('--margin',type=float,default=7e-11)
    ap.add_argument('--epochs',type=int,default=16)
    ap.add_argument('--out',type=str,help='Optional new gzip file for integer data')
    generate(ap.parse_args())
