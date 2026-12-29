"""Build the common exteriors using only the coupling-free part of the earlier signed generator."""
from base21 import *
from collections import defaultdict
from itertools import combinations,product
from functools import lru_cache
sys.path.insert(0,str(base/'signed'))
import law as source
from law import H,K,Z as S,P,G,hb,state as key,T as typ,hg as gbar,part
from common import shared,bridge,near
from cuts import configs
def setup(s,features='XYRJ'):
 assert 'X' in features and set(features)<=set('XYRJ')
 keys,eq,rows,_,_,tags=source.build(features.replace('Y','7'),(s.k,s.eq,[],{},s.onevec,[]))
 assert not rows and not tags
 s.limits=s.limits+[1]*(len(keys)-len(s.k))
 s.k=keys;s.eq=eq
 print('common law',features,len(s.k),len(s.eq),Counter(k[0]for k in s.k if k[0] in ('X','seven','R','J')),flush=True)
def matrices(s):
 yield from configs(s.k)
