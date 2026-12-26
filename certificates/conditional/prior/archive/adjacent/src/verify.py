"""Exact primal and dual checks. Python 3.10+, no optimizer or packages required."""
from extend import run,here,F,Counter
from mixed import T_LO,T_HI,GAP_LO,GAP_HI
import json,sys
def ensure(ok,msg):
    if not ok: raise ArithmeticError(msg)
def dot(d,x):
    return sum(w*x[i] for i,w in d.items())
def primal(data,x):
    keys,eq,ub,cost,total,names=data
    ensure(len(x)==len(keys) and all(type(a)==int and a>=0 for a in x),'coordinates')
    norm=dot(total,x)
    ensure(norm>0,'mass')
    for i,d in enumerate(eq):ensure(dot(d,x)==0,('equality',i))
    for i,d in enumerate(ub):ensure(dot(d,x)>=0,('inequality',i,names[i]))
    return F(x[keys['y',]],norm)
def dual(data,z):
    keys,eq,ub,cost,total,names=data
    den,bt,weights=z
    ensure(type(den)==int and den>0 and type(bt)==int,'denominator')
    residual=[0]*len(keys)
    def accumulate(row,mult):
        for j,w in row.items():residual[j]+=w*mult
    accumulate(total,bt)
    allrows=eq+ub
    for name,mult in weights.items():
        j=int(name)
        ensure(0<=j<len(allrows) and type(mult)==int and (j<len(eq) or mult>=0),('dual',j))
        accumulate(allrows[j],mult)
    # This coefficient vector pairs to at least bt on any feasible point.
    # Use normalization for square variables. For y <= 1 every other
    # coordinate is <= 1 except for sl, bounded by 10000 by each budget.
    loss=max([0]+[F(residual[j],w) for j,w in total.items()])
    loss+=sum(10000*max(0,residual[j]) for k,j in keys.items() if k[0]=='sl')
    loss+=sum(max(0,residual[j]) for k,j in keys.items() if j not in total and k[0] not in ('sl','y'))
    loss+=max(0,residual[keys['y',]]-den)
    return min(F(1),F(bt-loss,den))
def mustfail(fn):
    try:fn()
    except ArithmeticError:return
    raise ArithmeticError('negative control accepted')
def main(f):
    path=here.parent/'results'/f
    data=run(f)
    keys,eq,ub,cost,total,names=data
    print(len(keys),'variables,',len(eq),'homogeneous equalities,',len(ub),'inequalities')
    print(Counter(names))
    z=json.loads((path/'dual.json').read_text())
    lower=dual(data,z)
    print('Lower y',float(lower),'u',float(T_LO+lower*GAP_LO/6),'fraction',float(lower/(72*T_HI**6)))
    print('Multipliers',len(z[2]),Counter(names[int(j)-len(eq)] for j in z[2] if int(j)>=len(eq)))
    if not (path/'point.json').exists():raise ArithmeticError('missing primal')
    x=json.loads((path/'point.json').read_text())
    upper=primal(data,x)
    print('Upper y',float(upper),'gap',float(upper-lower),'Q, q',*(float(F(x[keys['old',i]],dot(total,x))) for i in ['Q','q']))
    ensure((len(keys),len(eq),len(ub))==(7586,2374,31358),'row counts')
    ensure(F('.31442634')<lower<=upper<F('.31443952'),'y interval')
    ensure(upper-lower<F('.00001318'),'gap')
    ensure(T_LO+lower*GAP_LO/6>F('.47081245'),'plaquette')
    ensure(lower>F('.7674')*72*T_HI**6,'share')
    ensure(F('.409721282008')<72*T_LO**6<72*T_HI**6<F('.409721282009'),'target interval')
    print('Target',float(72*T_LO**6),float(T_LO+12*T_LO**6*GAP_LO))
    mustfail(lambda:primal(data,[-1]+x[1:]))
    xx=x.copy();xx[keys['old','one']]+=1
    mustfail(lambda:primal(data,xx))
    mustfail(lambda:dual(data,[z[0],z[1],{**z[2],str(len(eq)):-1}]))
    ensure(dual(data,[z[0],z[1],{}])<=0,'empty certificate')
    print('PASS including four negative controls.')
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else 'bgcshrpwf')
