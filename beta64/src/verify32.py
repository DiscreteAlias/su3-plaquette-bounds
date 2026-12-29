"""Append explicit four-path inequalities and check their values at reference points."""
if not __debug__:raise SystemExit('Leave assertions enabled')
from pathlib import Path
import runpy,importlib
from fractions import Fraction as Q
from collections import Counter
import verify31 as v,corner32,outer32,erase32,slice32,linked32,eliminate32,tensor32
import short32,quickmode,quickretain,multipath32
from graph19 import read
from verify24 import dec,goal,t,delta,target
from verify30 import price30
from newbase import norm
def insert(s,z,module,tag,allbad=True):
    n=len(s.rows)
    module.append(s,read(tag))
    bad=v.violation(s,z,n)
    if allbad:assert sum(bad.values())==len(s.rows)-n
    print('Additional',tag,len(s.rows)-n,'violations',sum(bad.values()),'total',len(s.rows),flush=True)
    return sum(bad.values())
def group(s,z,tag):
    valid={'fourarm32','multipath32','corner32','outer32','mode32','retained32','open31','rotate29','heavy30','gram30','monogamy29','symmetric29','leap30','charged30','path31','swap31','splice31','reserve31','crossgeo31','envelope31','force31','erase32'}
    for name,data in read(tag):
        assert name in valid and data.isalnum()
        n=insert(s,z,importlib.import_module(name),data,name!='corner32')
        if name=='corner32':assert n==12
