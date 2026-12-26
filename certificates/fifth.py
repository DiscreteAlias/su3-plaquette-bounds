from family import *
from sevenforms import sevenpd
def final(d,B,m,ms,data,y,point):
    assert y>Q('.32456816706871') and T_LO+GAP_LO*y/6>Q('.47236974610408')
    assert y>Q('.79216819')*72*T_HI**6
    x,yy=point('standard5',d,B,m,ms,data)
    assert yy==Q(19971731382500359099649459961,57599999999999989160000000000)
    sevenpd(d,x)
    w,zz=point("upper5",d,B,m,ms,data,True,True)
    assert zz==Q(33286204679030716860706890317,95999999999999918094000000000)
    sevenpd(d,w)
    from probe import more
    more(d,w)
    assert zz<yy
    return zz
