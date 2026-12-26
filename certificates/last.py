from family import *
def last(d,B,m,ms,data,y,point):
    assert y>Q('.32402504436597833') and T_LO+GAP_LO*y/6>Q('.47228634866863392')
    assert y>Q('.79084260')*72*T_HI**6
    x,yy=point('alternate',d,B,m,ms,data)
    assert yy==Q(8307517228249836469030148339,24000000000000012895500000000)
    z,f=point('close4',d,B,m,ms,data,True,True)
    assert f==Q(8315904999651298123921580567,23999999999999976848500000000)
    return yy
