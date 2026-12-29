"""Additional positive-price cuts with vacant marks and matched leg inputs."""
from turnover21 import *
def legprices(s,rec):
 groups=list(diagonal(s))
 assert len(groups)==480
 bills=[q[-1] for q in groups]
 for g,c in rec:
  assert type(g)==int and 0<=g<len(groups)
  s.ge('turn.'+groups[g][0],prices20.support(s,bills,[g,c]))
