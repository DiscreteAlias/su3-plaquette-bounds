"""Measure the gain of the weighted path family in isolation.
Keep the same equations, charge floor, and exact fundamental-mark metric
in both cases. Only the path rows and their budgets toggle."""
from model import *
from pathlib import Path
import json
def subset(data,path):
    keys,eq,ub,cost,total,names=data
    def keep(s):
        return s.startswith('old.') or s in ('oldObjective','starMetric','energy','zCap','pathmargin') or (path and s=='path')
    inds=[i for i,s in enumerate(names) if keep(s)]
    return keys,eq,[ub[i] for i in inds],cost,total,[names[i] for i in inds]
def search():
    import build
    build.here=Path(__file__).resolve().parent/'isolate'
    data=emit()
    build.make_dual(subset(data,False))
    build.make_primal(subset(data,True),8e-10)
if __name__=='__main__':
    import sys
    if 'build' in sys.argv:search()
    from verify import run
    run(isolate=True)
