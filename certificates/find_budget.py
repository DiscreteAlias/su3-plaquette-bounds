"""Recompute the continuous signed allocation for an archived point.
Requires NumPy. Only the candidate generation is numerical.
"""
from majorant import *
from sevenforms import sevenpd
import numpy as np,sys
def supergain(tag,P,S,o,exact=False,pair=False):
    g=np.array(list(map(float,strength(tag,int(pair)))))
    m=np.min(g);ds=g-m
    lo=np.full(len(o),-22.); hi=lo+(35. if exact else 23.9)
    p=P.ravel()
    for it in range(41 if exact else 22):
        u=(lo+hi)*.5
        eta=np.exp(u*2)[:,None]
        v=np.sqrt(eta/(eta+ds[None,:]))
        a=g+2*eta+2*np.sqrt(eta*(eta+ds[None,:]))
        p1=0*lo
        p2=1+p1
        for j in range(47 if exact else 27):
            k=(p1+p2)*.5
            ak=a*(1-k[:,None])
            d=ak/(ak+m*k[:,None])
            b=(4*(d*d*S).sum(axis=1)-o*(2*k-k*k))>0
            p1=np.where(b,k,p1);p2=np.where(b,p2,k)
        z=m*k[:,None]/(ak+m*k[:,None])
        lhs=((z*z*S)*(2+v+1/v)).sum(axis=1)
        b=lhs>p
        lo=np.where(b,u,lo); hi=np.where(b,hi,u)
    R=m*k/(1-k)
    y=z*a
    gO=-R*k/4.
    val=((S*y).sum(axis=1)+gO*o-eta.ravel()*p).reshape(P.shape)
    if exact:
        z=z*np.sqrt(np.minimum(1,p/lhs))[:,None]*(1-2e-12)
        q=4*((1-z)**2*S).sum(axis=1)/o
        assert np.max(q)<1
        k=1-np.sqrt(1-q)
        sc=10**17
        cfg=np.column_stack((np.ceil(k*sc)+150000,np.floor(z*sc),np.ceil(v*sc))).astype('int64')
        return val,cfg.tolist()
    return val,y,gO,-eta.ravel()
def findshares(tag,x,pr,data,mode,iterations=120):
    n=4 if tag=='J' else 7
    groups=[[0],[1,2],[3,6],[4,5,7,8]] if n==4 else [list(range(36))]
    acts=[a for aa,tt in pr for a in aa]
    P=np.maximum(1e-14,x[np.array([q[0]for q in acts])]).reshape(len(pr),-1)
    T=np.maximum(1e-14,x[np.array([tt for aa,tt in pr])])
    F0=np.maximum(0,x[np.array([q[1]for q in acts])])
    o=np.maximum(1e-15,[dot(q[2],x) for q in acts])
    G,ss,osg,eta=supergain(tag,P,F0,o)
    use=np.zeros(len(pr),dtype=bool)
    for z in range(len(pr)):
        c=dot(capexpr(data[2],tag,z,0),x)
        if c>G[z,0]:G[z,0]=c;use[z]=True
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
                    if j==0 and use[z]:
                        for col,v in capexpr(data[2],tag,z,0).items():w[col]+=u*float(v)
                    else:
                        ix=z*P.shape[1]+j
                        for l,col in enumerate(sg):w[col]+=u*ss[ix,l]
                        for col,v in oc.items():w[col]+=u*osg[ix]*v
                        w[p1]+=u*eta[ix]
            scale=max(map(abs,w.values()))
            if dot(w,x)/scale<1e-12:violations.append({int(j):v/scale for j,v in w.items() if v})
    print('alloc',mode,tag,'failed',sum(s<=1 for s in ratios),'cuts',len(violations),'min ratio',float(min(ratios)),flush=True)
    return shares,violations

def regenerate(d,data,raw):
    n=dot(d[4],raw)
    x=np.array([i/n for i in raw])
    prof={tag:[info(d[0],tag,z) for z in range(count)] for tag,count in [('J',400),('seven',16)]}
    full={}
    for tag,pr in prof.items():
        acts=[a for aa,tt in pr for a in aa]
        P=x[np.array([q[0]for q in acts])].reshape(len(pr),-1)
        S=x[np.array([q[1]for q in acts])]
        O=np.array([dot(q[2],x) for q in acts])
        val,bounds=supergain(tag,P,S,O,True)
        parts,viol=findshares(tag,x,pr,data,1,220000 if tag=='seven' else 600)
        tab=exact_costs(tag)
        sh=[[[int(1e24*(1-1.e-13)*s[j]) for j in sorted(row)]for row,s in zip(tab,ev)]for ev in parts]
        m=P.shape[1]
        full[tag]=[[a,bounds[z*m:(z+1)*m]]for z,a in enumerate(sh)]
    certify_complete(d,data,raw,full)
    return full
if __name__=='__main__':
    from proof import stages,point
    for level,d,B,m,ms,data,y,sel,z in stages(5,fast=True):pass
    x,yy=point('fine5',d,B,m,ms,data)
    sevenpd(d,x)
    regenerate(d,data,x)
