"""Restore the homogeneous equalities by sparse rational elimination."""
from math import lcm,gcd
from fractions import Fraction as F
def patch(eq,x):
    rows={}
    for r in eq:
        a={k:F(v) for k,v in r.items() if v}
        for i,pr in rows.items():
            if i in a:
                h=a.pop(i)
                for j,v in pr.items():
                    z=a.get(j,0)-h*v
                    if z:a[j]=z
                    else:a.pop(j,None)
        if not a:continue
        p=max(a,key=lambda j:abs(float(a[j]))*max(x[j],1e-7))
        s=a.pop(p)
        rows[p]={j:v/s for j,v in a.items()}
    y=[round(float(z)*10**18) for z in x]
    for i,a in reversed(list(rows.items())):y[i]=-sum(y[j]*z for j,z in a.items())
    unit=lcm(*(z.denominator for z in y))
    y=[int(z*unit) for z in y]
    div=gcd(*y)
    return [z//div for z in y]
