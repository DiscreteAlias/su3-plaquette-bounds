"""Generate the optional certificates. Requires scipy and numpy."""
from optimize import *
from pathlib import Path
from fractions import Fraction as F
import json
here=Path(__file__).resolve().parent
D=10**260
def make_dual(data):
    keys,eq,ub,cost,total,names=data
    res=solve(data)
    (here/"raw.json").write_text(json.dumps(res.x.tolist()))
    coeff = {}
    for i,(line,r) in enumerate(zip(eq+ub,np.concatenate([res.eqlin.marginals[:-1],-res.ineqlin.marginals]))):
        u=round(F(D)*F(float(r))/max(abs(b) for b in line.values()))
        if u and (u>0 or i<len(eq)):coeff[i]=u
    scal=round(D*F(float(res.eqlin.marginals[-1]))/max(total.values()))
    (here/'dual.json').write_text(json.dumps([D,scal,coeff],sort_keys=True)+'\n')
def make_primal(data,margin):
    keys,eq,ub,cost,total,names=data
    from repair import patch
    dual=json.loads((here/'dual.json').read_text())[-1]
    res=solve(data,eps=margin,active={int(i)-len(eq) for i in dual})
    if not res:return
    x=patch(eq,res.x)
    def dot(d):return sum(z*x[j] for j,z in d.items())
    if any(dot(r) for r in eq):raise ArithmeticError("equality")
    bad=Counter(tag for tag,r in zip(names,ub) if dot(r)<0)
    print('min',min(x)/dot(total),'bad rows',bad,'y',x[keys[('y',)]]/dot(total))
    if bad or min(x)<0:raise ArithmeticError("primal repair")
    (here/'repaired.json').write_text(json.dumps(x)+'\n')
if __name__=='__main__':
    import sys
    data=emit()
    if 'p' not in sys.argv:make_dual(data)
    if 'd' not in sys.argv:make_primal(data, float(sys.argv[2]) if len(sys.argv)>2 else 2e-9)
