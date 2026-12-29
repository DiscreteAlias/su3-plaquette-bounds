"""Recover only geometry and coupling-independent rows, ignoring the old objective."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import sys,json,zipfile,hashlib
from functools import lru_cache
base=Path(__file__).resolve().parent
GRAPH = base.parents[1] / "certificates/conditional/prior/archive/adjacent/src"
DATA = base.parent / "data"
sys.path.insert(0, str(GRAPH))
import extend as ext


@lru_cache(None)
def geometry_bytes():
    # The checked-in geometry source is shared with the beta=6 certificate.
    raw = json.dumps(make(), separators=(",", ":")).encode()
    assert hashlib.sha256(raw).hexdigest() == "bad799d28ce0b0ba20afed7ee79c64059940275d59d788a7a557ec950892150a"
    return raw


@lru_cache(None)
def index_files():
    index = {}
    for path in sorted(DATA.glob("*.zip")):
        with zipfile.ZipFile(path) as z:
            for name in z.namelist():
                assert name.endswith(".json") and name not in index
                index[name] = path
    return index


def read(n):
    if n == "geometry":
        return json.loads(geometry_bytes())
    key = n + ".json"
    with zipfile.ZipFile(index_files()[key]) as z:
        return json.loads(z.read(key))


def pack(r):return [[j,v] for j,v in sorted(r.items()) if v]
def tu(t):return tuple(tu(z)for z in t)if type(t)==list else t
def make():
 k,e,r,_,n,t=ext.run('bgcshrpwf')
 assert (len(k),len(e),len(r))==(7586,2374,31358)
 assert k['floor',]==2890 and 2890 in e[1]
 del e[1]
 # Structural and reflection forms only. No probability or multiplier from the old beta.
 allowed=set('jointPSD priorPSD legGram product site siteClass GaussPair seamGram singleGram signedGram bridgeGram fourGram siteGram halfStar cubeGram sharedGram planeGram old.site old.coh old.p old.s old.adj'.split())
 selected=[(g,pack(a)) for g,a in zip(t,r) if g in allowed]
 print('geometry',len(k),len(e),len(selected),len(n))
 return [list(k),[pack(a)for a in e],selected,pack(n)]
def load():
 k,e,R,t=read('geometry')
 return {tu(w):i for i,w in enumerate(k)},[dict(row)for row in e],[(g,dict(row))for g,row in R],dict(t)
