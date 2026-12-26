#!/usr/bin/env python3
"""Evaluate the extra inequality 3 B* <= 2 V on the two Adjacent points.

Run python3 -B corner.py /path/to/Adjacent/src. The only dependence on
the existing verifier is its names-to-column mapping. No LP solve.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from collections import Counter
import json
import sys

def check(test,msg):
    if not test:
        raise ArithmeticError(msg)

def corner_row(keys):
    # Vertex keys are unordered pairs of outward labels, modulo permutation
    # and simultaneous conjugation. P_g uses the eight classes in paper order.
    verts=[((0,0),(0,3),(0,4)),((0,0),(0,5),(0,5)),((0,0),(0,6),(0,6))]
    counts=[(i,0,j,0,0,0,1,3-i-j) for i in range(4) for j in range(4-i)]
    row={keys['vertex',z]:2 for z in verts}
    row.update({keys['cnt',g]:-3 for g in counts})
    check(len(row)==13,'corner row size')
    return row

def display(q):
    """Exact lower/upper endpoints of the containing 10^-12 cell."""
    scale=10**12
    t=(q*scale)//1
    def f(k):
        return f'{k//scale}.{k%scale:012}'
    return '['+f(t)+', '+f(t+1)+')'

def main():
    path=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'deeper/reviewed/src').resolve()
    sys.path.insert(0,str(path))
    from extend import run
    keys=run('bgcshrpwf')[0]
    row=corner_row(keys)
    # Recount normalization from the individual signed square events.
    dual=(0,2,1,4,3,5,6)
    mass=Counter()
    for e,c,a,b,k in product(range(7),range(7),range(7),range(7),range(4)):
        rep=min((f[e],f[c],min(f[a],f[b]),max(f[a],f[b]),k)
                 for f in (tuple(range(7)),dual))
        mass[keys[rep]]+=1
    check(sum(mass.values())==7**4*4 and len(mass)==2888,'square normalization')
    for file,lb in (('point',Q('.039103909102')),('strong',Q('.004303941449'))):
        f=path.parent/'results'/'bgcshrpwf'/(file+'.json')
        x=json.loads(f.read_text())
        check(len(x)==len(keys) and all(type(i)==int and i>=0 for i in x),'invalid coordinates')
        norm=sum(x[j]*a for j,a in mass.items())
        b=Q(sum(x[j] for j,a in row.items() if a==-3),norm)
        v=Q(sum(x[j] for j,a in row.items() if a==2),norm)
        gap=b-2*v/3
        check(gap==Q(-sum(a*x[j] for j,a in row.items()),3*norm),'row mismatch')
        check(lb<gap<lb+Q(1,10**12),'unexpected violation')
        print(file,'B*',display(b),'2V/3',display(2*v/3),'excess',display(gap))
    print('PASS both assignments violate the additional vertex inequality')
if __name__=='__main__':
    main()
