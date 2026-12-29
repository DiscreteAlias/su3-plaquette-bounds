"""Additional Gram directions and projected group comparisons. Rebuild exact rows for proof."""
from outside20 import *
import prices20
def impose(s,rec):
 gs=list(prices20.assemble(s))
 for g,c in rec['prices']:
  assert type(g)==int and 0<=g<len(gs)
  r=prices20.support(s,gs,(g,c))
  s.ge('groupPrice',r)
 extendgrams(s,rec['grams'])
 last(s,rec)
