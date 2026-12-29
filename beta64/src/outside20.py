"""Evaluate other lattice reflections. Candidate extraction can use floats.
A counted failure is always checked by an exact integer direction."""
from common20 import *
import gram
def extendgrams(s,spec):
 gram.loadtests(s.k,spec,lambda r,tag:s.ge(tag,r))
