"""End-to-end replay. No LP or numerical separation needed."""
if not __debug__:raise SystemExit('Enable assertions')
import runpy
from pathlib import Path
from verify30 import *
import reserve31,crossgeo31,path31,pathrp31,swap31,splice31,bent31
import live31,force31,centergeo31,envelope31,check_path31
def violation(s,z,n,end=None):
    return Counter(t for t,r in zip(s.tags[n:end],s.rows[n:end],strict=True)if sum(v*z[j]for j,v in r.items())<0)
def trial(s,name):
    x=passed(s,name)
    z=read('wit'+name)
    assert all(env.test(s,z,k)[0]for k in (1,2))
    assert defect30.diagnostic(s,z)
    return x
