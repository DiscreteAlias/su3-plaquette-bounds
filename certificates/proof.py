"""Reconstruct all exact rows of the five nested models in order."""
from allocate import *
from positive import testax
from simple import simple,simple_rows
from pathlib import Path
import sys
sys.path.insert(0,str(folder/'review'/'dual'))
from rebate import projected_debit
from probability import tables
stash=folder/'evidence'
def debited(d,tables,proof):
    den,b,w=proof
    r=[0]*len(d[0])
    r[d[0]['y',]]=-den
    for j,v in d[4].items():r[j]+=b*v
    R=d[1]+d[2]
    for jj,a in w.items():
        i=int(jj)
        assert str(i)==jj and 0<=i<len(R) and type(a)==int
        assert i<len(d[1]) or a>=0
        for j,v in R[i].items():r[j]+=a*v
    debit=projected_debit(d,r,tables)
    value=min(Q(1),Q(b-debit,den))
    print("Projected lower values, debit, share",
          *[('-' if v<0 else '')+exact_digits(abs(v),18) for v in (value,T_LO+GAP_LO*value/6,debit/den,value/(72*T_HI**6))])
    return value
def stages(limit=4,fast=False):
    assert 1<=limit<=5
    kernel_tests()
    spectrum()
    d,B,m,z=base()
    data=start400(d,m)
    sel,z=rebuild(d,B,m,data,proofs/'last.json.gz')
    assert len(d[2])==69454
    if not fast:
        table=tables(d)
        y0=sharpen(d,z,table)
        initial=debited(d,table,z)
        assert Q('.32296261844856')<y0<initial and initial>Q('.32296311599458')
        x0=unpack(proofs/'conditional-point.json.gz')
        from diagnosis import signed_scan
        bad,examples=signed_scan(d,x0)
        assert tuple(map(sum,zip(*bad.values())))==(1986,867,586) and bad[0,0]==(0,0,0)
    ms,rep=atlas(d[0])
    print("Ordered cells",len(ms),"orbits",len(rep))
    previous=[]
    for level in range(1,limit+1):
        print("Rebuilding stage",level,flush=True)
        pack,sel,z=unpack(stash/f'd{level}.gz')
        if level==3:previous=[]
        assert pack[:-1]==previous
        previous=pack
        batch,prices=(pack[-1],[])if level<3 else pack[-1]
        extra(d,B,m,data,ms,batch)
        if prices:price_rows(d,prices)
        if level==4:simple_rows(d)
        assert (len(d[0]),len(d[1]),len(d[2]))==(44720,12602,[73659,75881,79354,83207,87929][level-1])
        cover(d,ms,sel,z)
        y=0
        if not fast:
            generic=sharpen(d,z,table)
            y=max(generic,debited(d,table,z))
            assert y>initial
            initial=y
            print("Best certified y, u, share",*[exact_digits(f,17) for f in (y,T_LO+GAP_LO*y/6,y/(72*T_HI**6))])
        yield level,d,B,m,ms,data,y,sel,z
def point(name,d,B,m,ms,data,cont=True,allocation=False):
    raw=unpack(stash/(name+'.gz'))
    xx,yy=tighten(d,raw)
    assert yy==testax(d,B,m,ms,xx,Q(1,10**12))
    legacy(d,xx)
    if cont:
        out,_=continuous(data,xx,True)
        assert out=={'J support':1600,'seven support':64,'J pairing':7200,'seven pairing':1152}
    if allocation:certify_allocations(d,data,xx,unpack(stash/(name+'alloc1.gz')),1)
    print('Feasible',name,yy,exact_digits(yy,17))
    assert yy<72*T_LO**6
    return xx,yy
def rejects(d,X):
    bad=Counter(tag for r,tag in zip(d[2],d[5]) if dot(r,X)<0)
    print("Rejected rows",sum(bad.values()),bad)
    return bad
def audit(limit=5):
    for lev,d,B,m,ms,data,y,sel,z in stages(limit):
        if lev==1:
            safe,ceiling=point('safe',d,B,m,ms,data,False)
            assert ceiling==Q(330313359957597605135614011,959999999999999965820000000)
        if lev==2:
            x,ceiling=point('better',d,B,m,ms,data)
            assert ceiling==Q(6026561715050772205182198379,17999999999999998084250000000)
            assert simple(d,x)==(11,Q(17104287168633672,71999999999999992337))
        if lev==3:
            rejects(d,x)
            xx,ceiling=point('full3',d,B,m,ms,data)
            assert ceiling==Q(4150739128820804786593898653,12000000000000001795250000000)
            assert y>Q('.32368008759884')
        if lev==4:
            bad=rejects(d,x)
            assert bad['twoSource']==11
            rejects(d,xx)
            from last import last
            ceiling=last(d,B,m,ms,data,y,point)
        if lev==5:
            from sevenforms import census
            old=unpack(stash/'close4.gz')
            assert census(d,old)==(759,237,66,34)
            assert rejects(d,old)['sevenAxial']>0
            assert census(d,x)==(767,238,66,46)
            from fifth import final
            ceiling=final(d,B,m,ms,data,y,point)
            from signed_budget import use,full
            use(d,ms,sel,z)
            signed=full(d,B,m,ms,data,point)
            assert y<signed<ceiling
        assert y<ceiling
    print('All arithmetic checks passed.')
if __name__=='__main__':audit(int(sys.argv[1])if len(sys.argv)>1 else 5)
