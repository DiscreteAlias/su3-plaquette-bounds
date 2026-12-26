"""Reconstruct the sparse rows and verify the exact proofs. Use Python 3.11 or later."""
from status import *
import argparse,hashlib,subprocess
def integrity():
    for line in (home/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1)
        if hashlib.sha256((home/f).read_bytes()).hexdigest()!=h:raise ArithmeticError(f)
    print('Manifest OK')
def floor():
    kernel_tests()
    d,B,mats,z=base()
    t=budgets(d)
    y=sharpen(d,z,t)
    assert y>Q('.32034911')
    prior_attack(d,B,mats)
    data=start400(d,mats)
    addcap(d,t,data)
    def stage(name,lines,bound):
        print('Checking',name)
        q=copydata(d)
        sel,z=rebuild(q,B,mats,data,proofs/(name+'.json.gz'))
        assert len(q[2])==lines
        b=sharpen(q,z,t)
        assert b>Q(bound)
        return q,b
    a,b1=stage('first',55960,'.32173213')
    c,b2=stage('refined',62549,'.32257229665236')
    del c
    f,b3=stage('fifth',65018,'.32274539')
    del f
    f,bb=stage('penultimate',67246,'.322863187005')
    del f
    m,b4=stage('last',FINAL_N,FINAL_FLOOR)
    assert b1<b2<b3<bb<b4<72*T_LO**6 and T_LO+GAP_LO*b4/6>Q(PLAQUETTE)
    print('Final floor and target',*[exact_digits(v,16) for v in (b4,T_LO+b4*GAP_LO/6,72*T_LO**6,T_LO+12*T_LO**6*GAP_LO)])
    den,b,w=unpack(proofs/'last.json.gz')[-1]
    # A multiplier with the wrong sign and an asymmetric or indefinite block must fail.
    def reject(call):
        try:call()
        except (AssertionError,ArithmeticError):return
        raise ValueError('corruption accepted')
    reject(lambda:dual(m,[den,b,{**w,str(len(m[1])):-1}]))
    reject(lambda:pd([[Q(1),Q(2)],[Q(2),Q(1)]]))
    print('Bad sign and indefinite matrix rejected.')
    return a,m,B,mats,data
def independent():
    fresh=home/'adversary'
    for cmd in ([fresh/'point'/'check.py',home/'prior'],[fresh/'dual'/'check.py',home/'prior'],
                [fresh/'math'/'cap_check.py'],[fresh/'math'/'check_extension.py',home]):
        subprocess.run([sys.executable,'-B',*cmd],cwd=home,check=True)

FINAL_N=69454
FINAL_FLOOR='.32296261844856'
PLAQUETTE='.47212321132153'
def face_failures(d,mats,x):
    from itertools import combinations
    def det(Q):
        if len(Q)==1:return Q[0][0]
        return sum((1-2*(j%2))*v*det([r[:j]+r[j+1:]for r in Q[1:]]) for j,v in enumerate(Q[0]))
    n=dot(d[4],x)
    bad=[]
    for idx,M in enumerate(mats):
        a=[[F(dot(r,x),n) for r in line]for line in M]
        seq=((s,det([[a[i][j] for j in s]for i in s]))for size in (1,2,3,4)for s in combinations(range(4),size))
        for s,value in seq:
            if value<0:
                bad.append((idx,s,value));break
    print('Signed face failures',len(bad),'first negative principal minor',bad[:1])
    return bad
def witness(a,m,B,mats,data):
    raw=unpack(proofs/'conditional-point.json.gz')
    x,yy=tighten(a,raw)
    assert Q('.32173213')<yy<Q('.335')<72*T_LO**6
    assert oldpsd(a,B,mats,x)==yy
    primal400(a,x)
    legacy(a,x)
    t,_=continuous(data,x)
    assert t=={'J support':1600,'seven support':64,'J pairing':800,'seven pairing':32}
    assert not face_failures(a,mats,x)
    def misses(sysd,pt):
        ss=Counter(s for r,s in zip(sysd[2],sysd[5]) if dot(r,pt)<0)
        print('Failures in later rows',sum(ss.values()),ss)
        return ss
    assert sum(misses(m,x).values())==767
    print('Lower floors and exact witness passed for their indicated models.')
    bad=x[:];bad[a[0]['DC',0,data[1][0][0][0]]]+=1
    try:primal(a,bad)
    except ArithmeticError:print('Damaged cap rejected.')
    else:raise ValueError('damaged cap accepted')

    assert yy==Q(401999928531080705644085549,1199999999999999176100000000)
    from diagnosis import signed_scan,render
    rows=[]
    out,examples=signed_scan(a,x,rows)
    assert len(rows)==6400
    assert render(rows)==(home/'checked'/'all-axial.csv').read_text()
    assert tuple(map(sum,zip(*out.values())))==(1986,867,586)
    assert out[0,0]==(0,0,0) and out[0,1]==(191,96,62)
    assert (0,1,(2,0,1,0),(1,0,1,1),Q(-917926793546304,11999999999999991761)) in examples
    print('Conditional obstruction and next separation check passed.')
