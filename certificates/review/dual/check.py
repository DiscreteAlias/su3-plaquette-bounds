"""Check the cap certificate with exact column identities and no numerical solver."""
from collections import Counter
from pathlib import Path
from itertools import chain
from fractions import Fraction as Q
import sys, gzip, json, resource
from contextlib import redirect_stdout
from io import StringIO
import face_debit
import probability
import spectrum_audit
import rows_audit
import rebate

if not __debug__:
    raise RuntimeError('Enable assertions.')
HERE = Path(__file__).resolve().parent
SOURCE = Path(sys.argv[1]).resolve() if __name__=='__main__' and len(sys.argv)>1 else HERE.parents[2]/'cascade'/'delivery'
sys.path.insert(0, str(SOURCE))
import deeper as gen

def read(path):
    def unique(z):
        d=dict(z)
        assert len(d)==len(z)
        return d
    with gzip.open(path,'rt') as f:
        return json.load(f,object_pairs_hook=unique)

def setup():
    d,B=gen.assemble(False)
    gen.tie(d)
    Z,P,_=read(SOURCE/'prior/certificates/channel-dual.json.gz')
    mats,_=gen.extend(d,B,Z,P)
    P,m,_=read(SOURCE/'prior/certificates/linked-dual.json.gz')
    gen.augment(d,P,m)
    Z,P,m,_=read(SOURCE/'prior/certificates/further-dual.json.gz')
    gen.further(d,B,mats,Z,P,m)
    assert tuple(map(len,d[:3]))==(44482,12600,51113)
    data=gen.start400(d,mats)
    pack=read(SOURCE/'evidence/last.json.gz')
    gen.extend400(d,B,mats,data,pack[0])
    gen.deep(d,B,mats,data,pack[1])
    return d,B,mats,data,pack

def verify(d,sel,z,tables):
    k,e,a,c,t,n=d
    assert type(sel)==list and sel==sorted(set(sel)) and all(type(i)==int and 0<=i<len(a) for i in sel)
    assert sorted(k.values())==list(range(len(k))) and len(n)==len(a) and c=={k['y',]:10000}
    D,b,w=z
    assert type(D)==type(b)==int and D>0 and all(str(int(j))==j and 0<=int(j)<len(e)+len(a) and type(v)==int and v for j,v in w.items())
    selected=set(sel)
    used=set()
    r=[0]*len(k)
    r[k['y',]]=D
    for i,x in t.items(): r[i]-=b*x
    for j,row in enumerate(chain(e,a)):
        mult=w.get(str(j),0)
        if mult and j>=len(e):
            i=j-len(e)
            assert i in selected and mult>0
            used.add(i)
        for idx,v in row.items():
            assert type(idx)==type(v)==int and 0<=idx<len(k)
            r[idx]-=mult*v
    assert len(set().union(*tables.values()))==sum(len(x) for x in tables.values())
    # r currently has the opposite sign to the residual in the report.
    cube=face_debit.face_debit(d,[-v for v in r])
    projected=rebate.projected_debit(d,[-v for v in r],tables)
    charges={}
    for tag,M in tables.items():
        assert all(type(v)==int and v>0 for v in M.values())
        cost=max([Q(0)]+[Q(-r[i],v) for i,v in M.items()])
        charges[tag]=cost
        for i,v in M.items():
            r[i]+=cost*v
    rest=Counter()
    for key,i in k.items():
        if key[0]=='sl': assert not r[i]
        if r[i]<0:
            assert key[0] in {'old','faces','floor','y'}
            rest[key[0]]-=r[i]
    total=sum(charges.values())+sum(rest.values())
    fee=rest['faces']+max(0,-r[k['old','one']])
    revised=total-fee+cube
    tmin,dtmin=spectrum_audit.energy(d)
    y=Q(b-total,D)
    u=tmin+dtmin*y
    y1=Q(b-revised,D)
    u1=tmin+dtmin*y1
    y2=Q(b-projected,D)
    u2=tmin+dtmin*y2
    assert 0<min(y,y1,y2)<=max(y,y1,y2)<1
    def dec(v,n=25):
        z=(abs(v)*10**n)//1
        return ('-' if v<0 else '')+f'{z//10**n}.{z%10**n:0{n}d}'
    print('Model',tuple(map(len,d[:3])),'selected',len(sel),'used',len(used),'equalities',len(w)-len(used))
    print('Path row incidences',sum(n[i] in {'path','pathmargin'} for i in used))
    print('Extra charges',[(g,dec(Q(v,D)))for g,v in rest.items()])
    print('Grouped charges',[(tag,dec(v/D))for tag,v in charges.items()])
    print('Raw',dec(Q(b,D)),'loss',dec(total/D),'y',dec(y),'u',dec(u))
    print('Face and one before',dec(Q(fee,D)),'after',dec(cube/D))
    print('Improved loss',dec(revised/D),'y',dec(y1),'u',dec(u1))
    print('Projected loss',dec(projected/D),'y',dec(y2),'u',dec(u2))
    return y,u,y1,u1,y2,u2,used

def controls(d,pack,tables):
    k,e,a,c,t,n=d
    sel,(D,b,w)=pack[-2:]
    def reject(fn):
        try:fn()
        except AssertionError:return
        raise ArithmeticError('Corruption accepted')
    reject(lambda:verify(d,sel,[D,b,{**w,str(len(e)):-1}],tables))
    reject(lambda:verify(d,sel,[D,b,{**w,str(len(e)+len(a)):1}],tables))
    reject(lambda:verify(d,sel,[D,b,{**w,'00':1}],tables))
    # Omit a leg in one of the stored cap mass rows.
    j=n.index('DCmass')
    r=a[j]
    bad={i:v for i,v in r.items() if i!=max(r)}
    a[j]=bad
    try:reject(lambda:probability.tables(d))
    finally:a[j]=r
    print('Rejected negative multiplier, bad row index, alias key and damaged cap row.')

if __name__=='__main__':
    with redirect_stdout(StringIO()):
        d,B,mats,data,pack=setup()
    assert tuple(map(len,d[:3]))==(44720,12602,69454)
    tbl=probability.tables(d)
    y,u,y1,u1,y2,u2,used=verify(d,*pack[-2:],tbl)
    assert len(pack[-2])==17968 and len(used)==15322 and len(pack[-1][-1])-len(used)==9908
    assert Q('.3229626184485631737106448')<y<Q('.3229626184485631737106449')
    assert Q('.4721232113215325432764316')<u<Q('.4721232113215325432764317')
    assert Q('.3229630555950386433921159')<y1<Q('.3229630555950386433921160')
    assert Q('.4721232784461340179356662')<u1<Q('.4721232784461340179356663')
    assert Q('.3229631159945899446123837')<y2<Q('.3229631159945899446123838')
    assert Q('.4721232877205901507149729')<u2<Q('.4721232877205901507149730')
    rows_audit.audit(d,B,mats,data,pack,used)
    controls(d,pack,tbl)
    print('PASS. Peak RAM KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
