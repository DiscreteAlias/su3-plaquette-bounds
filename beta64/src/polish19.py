"""Final separation. Support only, no assumption on a trial's feasibility."""
from broad19 import *
from itertools import combinations
def last(s,sp):
 s.addplane(sp['p'],False)
 expansion(s,[sp])
