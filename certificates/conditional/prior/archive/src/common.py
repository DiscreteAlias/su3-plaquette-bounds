from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
old=here.parent/'adjacent'
sys.path.insert(0,str(old/'src'))
from extend import *
here=Path(__file__).resolve().parent
from verify import ensure,dot
from functools import lru_cache
from math import isqrt
oldid='bgcshrpwf'
def prior(large=True):return run(oldid if large else oldid+'Z')
def priorpt(name='strong'):
    return json.loads((old/'results'/oldid/(name+'.json')).read_text())
hb=(0,2,1,3,4)
K=H=range(4)
def bridge(e,c,t,k,l):
    return ('bridge',min((e,c,t,k,l),(c,e,t,l,k),(hb[e],hb[c],hb[t],k,l),(hb[c],hb[e],hb[t],l,k)))
def near(e,c,t,g):
    return ('near',min((e,c,t,g),(hb[e],hb[c],hb[t],(g[0],g[2],g[1],g[3]))))
def sq(e,c,a,b,k):return (*flips(e,c,a,b),k)
def shared(e,c,s,u,v):
    return ('shared',min((e,c,s,u,v),(c,e,s,v,u),(e,c,s,u[::-1],v[::-1]),(c,e,s,v[::-1],u[::-1])))
