"""Integer-only verification of the free LP's primal and dual certificate files.
Run with Python 3.9+, standard library only. Use python verify.py.
The proof of model inclusion and its constants is a separate step.
"""
from model import *
from pathlib import Path
import json

here=Path(__file__).resolve().parent
def ensure(ok, msg):
    if not ok: raise ArithmeticError(msg)
def dot(d, x):
    return sum(w*x[i] for i,w in d.items())
def run(isolate=False, negative=None):
    data=emit()
    if isolate:
        from ablation import subset
        keys,eq,ub,cost,total,names=subset(data,True)
    else:keys,eq,ub,cost,total,names=data
    here_data=here/'isolate' if isolate else here
    print(len(keys), 'variables,',len(eq),'homogeneous equalities,',len(ub),'inequalities')
    print(Counter(names))
    x=json.loads((here_data/'repaired.json').read_text())
    if negative=='mass':x[0]+=1
    if negative=='sign':x[0]=-1
    ensure(len(x)==len(keys) and all(type(a)==int and a>=0 for a in x),'coordinates')
    norm=dot(total,x)
    ensure(norm>0,'mass')
    for r,d in enumerate(eq):ensure(dot(d,x)==0,('eq',r))
    for r,d in enumerate(ub):ensure(dot(d,x)>=0,('ineq',r))
    upper=F(x[keys[('y',)]],norm)
    print("Feasible y",float(upper))
    for tag,allowed in [('q',[1,2,3,4,5,6]),('Q',[3,4,5,6])]:
        print(tag,float(F(sum(total[j]*x[j] for k,j in keys.items() if len(k)==5 and k[0] in allowed),norm)))
    for tag,indices in [('b0',[0]),('bF',[1,2])]:
        print(tag,float(F(sum(x[keys[(*flips(e,5,0,0),k)]] for e in indices for k in range(4)),norm)))
    den,bt,dual=json.loads((here_data/'dual.json').read_text())
    if isolate:
        # Dual for the smaller problem, feasible point for the larger one.
        keys,eq,ub,cost,total,names=subset(data,False)
    if negative=='multiplier':dual[str(len(eq))]=-1
    if negative=='empty':dual={}
    ensure(type(den)==int and den>0 and type(bt)==int,'denominator')
    residual=[0]*len(keys)
    def accumulate(row,mult):
        for j,w in row.items():residual[j]+=w*mult
    accumulate(total,bt)
    allrows=eq+ub
    for name,mult in dual.items():
        j=int(name)
        ensure(0<=j<len(allrows) and type(mult)==int and (j<len(eq) or mult>=0),('dual',j))
        accumulate(allrows[j],mult)
    # The sum below is >= bt on a normalized feasible point.
    # All mass coordinates are nonnegative, with dot(total,x)=1.
    # In proving a lower bound <1 we may assume y<=1. Path auxiliaries
    # are then each <=10000 by their group's upper bound.
    loss=max([0]+[F(residual[j],w) for j,w in total.items()])
    loss+=sum(10000*max(0,residual[j]) for k,j in keys.items() if k[0]=='sl')
    loss+=sum(max(0,residual[j]) for k,j in keys.items() if k[0] in ('old','cnt','floor','hist'))
    loss+=max(0,residual[keys[('y',)]]-den)
    lower=min(F(1),F(bt-loss,den))
    print("Dual y",float(lower),"gap",float(upper-lower))
    if isolate:
        ensure(F('.29835070')<lower<=upper<F('.2983531'),'path comparison interval')
        ensure(upper-lower<F('.00000239'),'comparison gap')
        print('PASS. The entire family of path margins adds at most',float(upper-lower),'in the reduced model.')
        return
    ensure(not any(names[int(i)-len(eq)] in ('path','pathmargin') for i in dual if int(i)>=len(eq)),'direct path multiplier')
    ensure(F('.30821998')<lower<=upper<F('.30823531'),'certificate interval')
    from mixed import T_LO, GAP_LO
    ensure(T_LO+lower*GAP_LO/6>F('.46985945'),'plaquette floor')
    print('Wilson lower limit',float(T_LO+lower*GAP_LO/6))
    print('PASS for this specific finite relaxation.')
if __name__=='__main__':run()
