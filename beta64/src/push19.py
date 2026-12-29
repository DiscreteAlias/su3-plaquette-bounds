from flow19 import *
import tune19
def refill(s,data):
 for z in data:
  tune19.include(s,z['t'])
  add(s,z['a'])
  support(s,z['q'])
def rebuild(dat):
 s=complete();refill(s,dat);return s
