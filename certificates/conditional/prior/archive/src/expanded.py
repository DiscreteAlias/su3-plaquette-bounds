"""One further round, appending every violated minor direction at the base point."""
from certify import *
from minors import violated
def main():
    base=prior()
    v=read('directions')
    k=build('RJ7xVDCU',base,[])[0]
    x=read('point')
    v+=violated(k,x,True)
    d=build('RJ7xVDCU',base,None,v)
    ensure(len(d[0])==39934 and len(d[1])==11442 and len(d[2])>43620,'sweep system')
    # New M tests are interlaced with other rows by the generator. Rebuild
    # the base and check containment, including any duplicate multiplicities.
    d0=build('RJ7xVDCU',base,None,v[:-1066])
    def rows(d):
        return Counter((name,tuple(sorted(r.items()))) for r,name in zip(d[2],d[5]))
    ensure(d0[0]==d[0] and d0[1]==d[1] and d0[4]==d[4] and not(rows(d0)-rows(d)),'lost base constraint')
    ensure(primal(d0,x)<F('.31559'),'base primal')
    bad=sum(dot(r,x)<0 for r in d[2])
    print('Expanded inequalities',len(d[2]),'new distinct rows',len(d[2])-43620,'negative slacks',bad)
    ensure(0<bad==len(d[2])-43620,'all new rows separate')
    z=read('sweep')
    lower=dual(d,z)
    raw,t=losses(d,z)
    ensure(raw-t==lower,'second dual cross-check')
    ensure(len(d[2])==44633 and bad==1013 and len(z[2])==25685,'claimed counts')
    ensure(lower>F('.31551656') and T_LO+GAP_LO*lower/6>F('.47097985'),'expanded floor')
    ensure(lower>F('.77007')*72*T_HI**6 and t<F('2.197e-8'),'expanded coverage and residual')
    print('Expanded nonzero multipliers',len(z[2]),'raw',float(raw),'residual charge',float(t))
    print('Expanded lower y',float(lower),'u',float(T_LO+GAP_LO*lower/6),'share',float(lower/(72*T_HI**6)))
    ensure(lower>dual(d0,read('dual')),'expected a strict improvement')
    print('PASS. The expanded problem has a new lower certificate. It has no upper certificate here.')
if __name__=='__main__':main()
