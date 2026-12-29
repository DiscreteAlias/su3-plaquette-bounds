"""Exact replay for the reflected conditional comparisons at beta=32/5."""
if not __debug__:raise SystemExit("Enable assertions")
import runpy
from pathlib import Path
from copy import copy
from verify29 import *
import conditional30,heavy30,gram30,adjacent30,leap30,common30,flow30,charged30,defect30
def passed(s,name):
    z=read('wit'+name)
    y=lincheck(s,z,name)
    assert C.verify(s,z)
    print('Verified trial',name,y,dec(t[1]+delta[1]*y),flush=True)
    return y
def price30(s,tag,n):
    b=copy(s);b.rows=b.rows[:n];b.tags=b.tags[:n]
    assert len(b.rows)==n
    y=v.check2(b,tag)
    assert y is not None and y==v.price(b,tag)
    a=read('dual'+tag)[len(b.eq)+1:]
    assert all(i>0 for i in a[91028:91100])
    print('Verified price',tag,n,y,dec(t[0]+delta[0]*y))
    print('Active',Counter(k.split('.')[0] for i,k in enumerate(b.tags)if i>=97988 and a[i]>0),flush=True)
    return y


import envelope30 as env
