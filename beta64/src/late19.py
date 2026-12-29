from bounds19 import *
import metric19 as met
def expansion(s,spec):
 for z in spec:
  refill(s,[z]);met.metric(s,z['t'])
def state():
 ds=read('data8')
 s=rebuild(ds);met.baseline(s,ds)
 return s
