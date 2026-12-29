"""Independent SU(3) Wilson modes at beta 32/5. Only stock Python.
All acceptance arithmetic is integral or rational. Floats in the report are descriptive.
"""
from fractions import Fraction as Q
from math import factorial as fact
from itertools import product
if not __debug__: raise SystemExit("Enable assertions")
X=Q(16,15)
H=400
DEG=670
UNIT=1<<3072

def walk():
    # Forward, downward-rounded convolution by 3+bar3, indexed by height and p.
    B=(H+DEG)//2+1
    def blank():return [[0]*(h+3)for h in range(B+2)]
    v=blank();v[0][1]=UNIT
    z=blank();z[0][1]=UNIT
    for k in range(1,DEG+1):
        M=min(k,H+DEG-k)
        w=blank();D=15*k
        for h in range(M+1):
            prev,mid,nex=v[h-1],v[h],v[h+1]
            r=w[h];a=z[h]
            for i in range(1,h//2+2):
                s=prev[i-1]+prev[i]+mid[i-1]+mid[i+1]+nex[i]+nex[i+1]
                if s:
                    r[i]=r[h+2-i]=(s<<4)//D
                    if h<=H:a[i]+=r[i]
        v=w
    C={(p,h-p):z[h][1+min(p,h-p)] for h in range(H+1) for p in range(h+1)}
    tail=UNIT*(6*X)**(DEG+1)/fact(DEG+1)/(1-6*X/(DEG+2))
    E=DEG*2187+1+int(tail)
    assert min(C.values())>E*10**40
    return C,E

def d(s):
    p,q=s
    return (p+1)*(q+1)*(p+q+2)//2

def neighbors(s):
    p,q=s
    return [(j,r)for j,r in enumerate(((p-1,q),(p+1,q-1),(p,q+1)))if min(r)>=0]

def logs(C,E):
    # Lower bounds on the directed geometric means, via binary blocks of 1/16.
    best=None;n=0
    for s,v in C.items():
        if not 0<sum(s)<H:continue
        n+=1
        vals=neighbors(s);D=d(s)
        assert sum(d(r)for j,r in vals)==3*D
        def lower(r):
            u=(C[r]*D<<48)//((v+E)*d(r))
            assert u>0
            return (u**16).bit_length()-1-48*16
        m=sum(d(r)*lower(r)for j,r in vals)
        assert m>=-18*3*D,(s,m,D)
        key=Q(m,3*D),s
        best=key if best is None else min(best,key)
    assert n==80199
    assert Q(1,2**18)>Q(448,1000)**16
    print("Geometric mean tests",n,"through height",H-1,"smallest log lower in sixteenths",best,flush=True)

if __name__=='__main__':
    C,E=walk()
    T=Q(C[1,0],3*(C[0,0]+E));U=Q(C[1,0]+E,3*C[0,0])
    assert Q(44783821884081799,10**17)<T<U<Q(44783821884081800,10**17)
    print("Full walk",len(C),"t≈",float(T),"largest relative error",float(Q(E,min(C.values()))),flush=True)
    logs(C,E)

def retained(C,E):
    L=10**26
    t0=C[1,0]*L//(3*(C[0,0]+E))
    t1=(C[1,0]+E)*L//(3*C[0,0])+1
    scale=L**2
    upper6=(C[2,0]+E)*scale//(3*C[0,0])+1
    upper8=(C[1,1]+E)*scale//(3*C[0,0])+1
    assert C[2,0]*10**7>3072814*3*(C[0,0]+E)
    assert C[1,1]*10**7>4846699*3*(C[0,0]+E)
    def cas(r):
        p,q=r
        return p*p+q*q+p*q+3*p+3*q
    def coupling(s,r):
        # 6 times the mixed Casimir eigenvalue.
        return cas(r)-cas(s)-4
    def record(name,y,s,mode):
        if name not in best or y<best[name][0]:
            best[name]=(y,s,mode)
        assert y>=targets[name]*scale
    targets={'total':Q(3*t1*t1,scale),'octet':Q('.4846699'),'sextet':Q('.3072814'),
             'singlet+.05':Q('.0867726'),'anti+.06':Q('.2308314')}
    best={};examined=[0,0,0,0]
    for s in C:
        p,q=s
        if p+q>=H:continue
        N=[r for j,r in neighbors(s)]
        A=[C[r]*L//(C[s]+E)for r in N]
        W=[d(r)for r in N];D=d(s)
        total=t0*sum(A)
        examined[0]+=1
        if p+q:record('total',total,s,None)
        for h,r in enumerate(N):
            examined[1]+=1
            sing=Q(D,3*W[h]);assert 0<=sing<=1
            y=total-t0*sing*A[h]
            if s!=(1,0) or r!=(0,0):assert y>upper8
            else:examined[2]+=1
            record('octet',y,s,r)
            record('singlet+.05',t0*sing*A[h]+Q(total,20),s,r)
        # Recover partial transpose eigenvalues from their three moments.
        Xs=[coupling(s,r)for r in N]
        for b in [(p+1,q),(p-1,q+1),(p,q-1)]:
            if min(b)<0:continue
            y=coupling(s,b)
            pi=[]
            for x in Xs:
                others=[z for z in Xs if z!=x]
                if not others:c=Q(1)
                elif len(others)==1:
                    a=others[0];c=Q(-y-a,x-a)
                else:
                    a,g=others;c=Q((y+a)*(y+g)+9*y,(x-a)*(x-g))
                pi.append(c)
            assert sum(pi)==1 and sum(x*w for x,w in zip(Xs,pi))==-y
            assert sum(x*x*w for x,w in zip(Xs,pi))==y*y+9*y
            W6=[(1+w*D/a)/2 for a,w in zip(W,pi)]
            assert min(W6)>=0 and max(W6)<=1
            six=t0*sum(a*z for a,z in zip(A,W6))
            if s!=(0,1)or b!=(0,0):assert six>upper6
            else:examined[3]+=1
            record('sextet',six,s,b)
            record('anti+.06',total-six+Q(3*total,50),s,b)
    assert examined==[80200,239800,1,1] and set(best)==set(targets)
    print('Finite checks (labels, modes, special 8, special 6)',*examined)
    for name,(n,s,b)in sorted(best.items()):
        print(name,'minimum lower endpoint',int(n*10**14//scale),'in units 1e-14, at',s,b)
    print('RETAINED FOUR SUPPORTS PASS')
if __name__=='__main__':retained(C,E)
