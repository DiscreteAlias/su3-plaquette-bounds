from verify28 import *
from newbase import norm
def append(s):
    data=H.positions(s)
    tests=[
    ('two faces',A.triangle(data,7,1,4,(F(9,10),)*3),{5:1,13:75}),
    ('one face',H.forms(data,'single',1,1),{1:1,5:500}),
    ('rectangle',H.forms(data,'rect',0,7),{3:3,6:3,15:1000}),
    ('retained',T.pools(data,2,2,7,6),{6:1,14:81})]
    for name,table,w in tests:
        vec=[w.get(i,0) for i in range(16)]
        r=H.proposal(table,vec)
        s.ge('four29',norm(r))
