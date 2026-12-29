from polish19 import *
from upper19 import lincheck,conecheck,full
from allplane19 import restore
from verify19 import sharper
from limits19 import simple
def prior():
 s=get();plus(s,read('broad'));last(s,read('last'))
 assert (len(s.k),len(s.eq),len(s.rows))==(16840,3590,22950)
 return s
def values(s,z):
 m=z[s.one]
 return np.array([v/m for v in z])
