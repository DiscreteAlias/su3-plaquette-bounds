"""Verify all certificate levels with exact integer and rational arithmetic."""
from extra import *
from channels6 import directed_check,channel_rows
if not __debug__:raise RuntimeError('Use Python with assertions enabled')
cert=root/'certificates'
def unpack(f):
    def unique(pairs):
        d=dict(pairs)
        assert len(d)==len(pairs)
        return d
    with gzip.open(f,'rt')as h:return json.load(h,object_pairs_hook=unique)
def exact_digits(y,places=14):
    s=10**places;n=y*s//1
    return f'{n//s}.{n%s:0{places}d}'
def short(d,pt):
    k=d[0];n=dot(d[4],pt)
    p,S,O,fc,Q,G=[F(dot(r,pt),n)for r in linkrows.masses(lambda *t:k[sq(*t)])]
    u=lambda s:F(pt[k['old',s]],n)
    J=u('a')/4;B=u('h')/4;f=u('f')
    D=u('z');w=linkrows.U;rho=F('.363408767956')
    assert 1==p+4*S+2*O+4*J+4*B+f and u('q')==S+O+2*J+3*B+f
    assert D==F('.03948') and p>=D>=0
    z,b,g=map(F,('.00450','.00704','.004'))
    x=D-z;r=p-D-x;c=(S-x-b)/2;dd=O-z-2*b
    e=(J-g-c)/2;h=B-b-2*g;j=f-dd-2*h
    triples=[(r,x,z),(x,c,b),(z,b,dd),(c,e,g),(b,g,h),(dd,h,j)]
    assert all(a>0 and a*v>t*t for a,t,v in triples)
    assert D*O>(S-D)**2
    a=(p-D)*(p+S);b=D*(S+O)
    t=(p+S)**2-a-b
    assert t<=0 or 4*a*b>t*t
    assert w>18*T_HI**6 and rho>GAP_HI/(6*T_LO)
    assert Q/4*(p-G/6)>w*(p+rho*D)**2 and fc*p>w*(p+rho*D)**2
    print('Six binary blocks, full R family, all real trial scales PASS')
    print('Minimum binary determinant >',exact_digits(min(a*v-t*t for a,t,v in triples)))
    print('p, S, O, D, f_coh, qF, G',*[exact_digits(t)for t in (p,S,O,D,fc,Q,G)])
def summary(d,z):
    k,e,u,c,total,names=d
    b=test_dual(d,z)
    # Independent accumulation with opposite residual convention
    den,base,items=z
    assert all(type(x)==int for x in (den,base)) and den>0 and all(str(int(x))==x for x in items)
    rows=e+u
    r=[0]*len(k);r[k['y',]]=den
    for j,v in total.items():r[j]-=v*base
    for code,m in items.items():
        i=int(code)
        assert type(m)==int and 0<=i<len(rows) and (i<len(e) or m>=0)
        for j,v in rows[i].items():r[j]-=v*m
    gap=max([F(0)]+[F(-r[j],m)for j,m in total.items()])
    gap+=sum(max(0,-r[j])*(10000 if key[0]=='sl' else 1)for key,j in k.items()if j not in total)
    assert b==F(base-gap,den)
    print('Counts',len(k),len(e),len(u),'exact floors y, u and target share',*[exact_digits(x)for x in [b,T_LO+b*GAP_LO/6,b/(72*T_HI**6)]])
    return b
def copydata(d):
    k,e,u,c,t,n=d
    return k.copy(),e[:],u[:],c,t,n[:]
def basecert(d,B):
    dirs,z=unpack(cert/'arm-dual.json.gz')
    append(d,B,dirs)
    pt=unpack(cert/'arm-point.json.gz')
    assert (len(d[0]),len(d[1]))==(44356,12445)
    y=test_point(d,B,pt,F('1e-7'))
    short(d,pt)
    val=summary(d,z)
    assert val>F('.31703406') and T_LO+val*GAP_LO/6>F('.47121287')
    assert F('.34')<y<F('.340000000001')<72*T_LO**6
    print('Original arm directions',len(dirs),'upper y exactly',y)
    # Reject a damaged mass, a wrong inequality sign and an indefinite 2 by 2 matrix.
    def fail(func):
        try:func()
        except (AssertionError,ArithmeticError):return
        raise ValueError('false acceptance')
    tx=pt[:];tx[39934]+=1
    fail(lambda:primal(d,tx))
    fail(lambda:dual(d,[z[0],z[1],{**z[2],str(len(d[1])):-1}]))
    fail(lambda:pd([[F(1),F(2)],[F(2),F(1)]]))
    print('Three corruption controls failed as required.')
    return pt
def extend(d,B,Z,P):
    pairs,mats=tensor(d)
    start(d,mats)
    for cuts,ts,js,other in Z:
        assert other==[]
        append(d,B,cuts)
        for i,u in ts:
            assert type(i)==int and 0<=i<34
            tcut(d,mats,i,u)
        if js:
            assert all(0<=a<1000 and b==c==0 for a,b,c in js)
            conditional(d,js)
    n=len(d[2])
    channel_rows(d,P)
    print('New rows by kind',Counter(d[5][45203:]))
    assert (len(d[0]),len(d[1]),len(d[2]))==(44482,12480,48373)
    return mats,n
def enhanced(d,B,arm):
    Z,P,z=unpack(cert/'channel-dual.json.gz')
    mats,n=extend(d,B,Z,P)
    from tensor_audit import tensor_audit
    tensor_audit(d,mats,sq)
    lo=summary(d,z)
    assert lo>F('.31963707') and T_LO+lo*GAP_LO/6>F('.47161256') and lo>F('.78013294')*72*T_HI**6
    bad=[j for j in range(n,len(d[2]))if dot(d[2][j],arm)<0]
    print('Earlier arm point fails directed rows',len(bad),'out of',len(d[2])-n)
    assert len(bad)==276
    x=unpack(cert/'channel-point.json.gz')
    nrm=dot(d[4],x)
    shift=F('1e-8')
    y=test_point(d,B,x,shift)
    assert lo<=y<F('.335')<72*T_LO**6
    print('Extended model feasible y exactly',y)
    pivs=0
    for M in mats:
        A=[[dot(r,x)for r in s]for s in M]
        for i in range(4):A[i][i]-=shift*nrm
        pivs+=pd(A)
    assert pivs==136
    print('Additional 4 by 4 cube blocks pass after shift 1e-8. Pivots',pivs)
    p,S,O,fc,Q,G=[F(dot(r,x),nrm)for r in linkrows.masses(lambda *t:d[0][sq(*t)])]
    D=F(x[d[0]['old','z']],nrm);w=linkrows.U;rho=F('.363408767956')
    assert Q/4*(p-G/6)>w*(p+rho*D)**2 and fc*p>w*(p+rho*D)**2
    from diagnose import extra_tests
    extra_tests(d[0],x,nrm)
    from follow import augment
    P,m,z=unpack(cert/'linked-dual.json.gz')
    augment(d,P,m)
    assert (len(d[0]),len(d[1]),len(d[2]))==(44482,12600,49211)
    zz=summary(d,z)
    assert zz>F('.31994192') and T_LO+GAP_LO*zz/6>F('.47165937')
    assert zz>F('.78087699')*72*T_HI**6
    nj=sum(dot(r,x)!=0 for r in d[1][-120:])
    nv=sum(dot(r,x)<0 for r in d[2][48373:])
    print('Previous witness fails',nj,'new equations and',nv,'new inequalities')
    assert (nj,nv)==(96,364)
    linked=cert/'linked-point.json.gz'
    assert linked.exists()
    x=unpack(linked)
    y=test_point(d,B,x,F('1e-9'))
    assert zz<y<F('.33500001')<72*T_LO**6
    nrm=dot(d[4],x)
    print('Linked witness y exactly',y)
    pivs=0
    for M in mats:
        A=[[dot(r,x) for r in s]for s in M]
        for i in range(4):A[i][i]-=F('1e-9')*nrm
        pivs+=pd(A)
    assert pivs==136
    print('All 680 pivots positive after subtracting 1e-9 I.')
    p,S,O,fc,Q,G=[F(dot(r,x),nrm)for r in linkrows.masses(lambda *t:d[0][sq(*t)])]
    D=F(x[d[0]['old','z']],nrm)
    assert Q/4*(p-G/6)>w*(p+rho*D)**2 and fc*p>w*(p+rho*D)**2
    assert D*O>(S-D)**2
    a=(p-D)*(p+S);b=D*(S+O)
    assert 4*a*b>((p+S)**2-a-b)**2
    print('Linked point also passes continuous scalar tests.')
    extra_tests(d[0],x,nrm,linked=True)
    from continuation import check_event,further
    check_event(d,x)
    fname=cert/'further-dual.json.gz'
    assert fname.exists()
    W,P,m,z=unpack(fname)
    further(d,B,mats,W,P,m)
    assert (len(d[0]),len(d[1]),len(d[2]))==(44482,12600,51113)
    assert len(mats)==34
    val=summary(d,z)
    assert val>F('.32034805') and T_LO+val*GAP_LO/6>F('.47172174')
    assert val>F('.78186822')*72*T_HI**6
    assert F(z[1],z[0])-val<F('0.000001332')
    assert len(z[2])==20866
    selection=unpack(root/'evidence/search-rows.json.gz')
    assert selection==sorted(set(selection)) and len(selection)==13469
    assert 0<=min(selection) and max(selection)<51113
    assert {int(i)-len(d[1]) for i in z[2] if int(i)>=len(d[1])}<=set(selection)
    bad=Counter(d[5][j]for j in range(49211,len(d[2])) if dot(d[2][j],x)<0)
    print('Linear rows rejecting the linked point among the 1902 additions',sum(bad.values()),bad)
    used={int(i)-len(d[1]) for i in z[2] if int(i)>=len(d[1])}
    assert len(used)==10891 and all(d[5][i] not in ('path','pathmargin') for i in used)
    slacks={j for key,j in d[0].items() if key[0]=='sl'}
    assert len(slacks)==84
    rows=d[1]+d[2]
    assert all(slacks.isdisjoint(rows[int(i)]) for i in z[2])
    print('The final dual is independent of every weighted path row and all 84 path auxiliaries.')
    assert sum(bad.values())==860 and bad['fixedMinor']>0
    witness=cert/'further-point.json.gz'
    assert witness.exists()
    pt=unpack(witness)
    y=test_point(d,B,pt,F('1e-9'))
    assert y==F(8040000000000000000,24000000000000000883)
    assert val<y<F('.335')<72*T_LO**6
    nrm=dot(d[4],pt)
    pivs=0
    for M in mats:
        A=[[dot(r,pt) for r in s]for s in M]
        for i in range(4):A[i][i]-=F('1e-9')*nrm
        pivs+=pd(A)
    assert pivs==136
    print('Final witness y exactly',y)
    print('All 680 leading pivots pass on the final system after shift 1e-9.')
    p,S,O,fc,Q,G=[F(dot(r,pt),nrm)for r in linkrows.masses(lambda *t:d[0][sq(*t)])]
    D=F(pt[d[0]['old','z']],nrm)
    a=(p-D)*(p+S);b=D*(S+O)
    assert Q/4*(p-G/6)>w*(p+rho*D)**2 and fc*p>w*(p+rho*D)**2
    assert D*O>(S-D)**2 and 4*a*b>((p+S)**2-a-b)**2
    print('Final point passes the continuous scalar tests.')
    extra_tests(d[0],pt,nrm,linked=True)
    # A single small integer direction deliberately outside the saved relaxation.
    def event(a,b):
        return F(pt[d[0][state('J',0,0,a,b,(0,1,2,0),(3,0,0,0))]],nrm)
    q=sum(event(a,b)*(-1 if bool(a)!=bool(b) else 1) for a,b in product(range(4),repeat=2))
    assert q==F(-1227242678099967,24000000000000000883)<0
    print('Further point fails extra (1,-1) direction, exact slack',q)
def check():
    directed_check()
    assert F('.409721282008')<72*T_LO**6<72*T_HI**6<F('.409721282009')
    assert F('.485445154978')<T_LO+12*T_LO**6*GAP_LO<T_HI+12*T_HI**6*GAP_HI<F('.485445154979')
    d,B=assemble();tie(d)
    arm=basecert(copydata(d),B)
    enhanced(d,B,arm)
    print('PASS integer verification of all stated certificates')
if __name__=='__main__':check()
