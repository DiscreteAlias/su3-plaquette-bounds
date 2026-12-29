"""Reprice simultaneous supports at 32/5. Each proposal must pass the original pivot tests."""
from functools import lru_cache
import charged30, leap30, splice31
def adapt(name,plan):
    if name=='charged30':
        for a in plan:
            if a[5]:a[5]=move('occupied',a[3],a[4],tuple(a[5]))
    if name=='leap30':
        for a in plan:
            if a[0]=='e':
                for b in a[3]:b[3]=move('product',0,b[2],tuple(b[3]))
    if name=='splice31':
        for a in plan:
            a[7]=[move('product',0,a[4],tuple(c)) if c else c for c in a[7]]
    return plan
@lru_cache(None)
def move(kind,h,m,code):
    def accepts(v):
        try:
            if kind=='occupied':charged30.demand(h,m,v)
            else:splice31.support(m,v)
        except AssertionError:
            return False
        return True
    if accepts(code):return list(code)
    for scale in (99,98,97,96,95,90,80,60,40,20,10,1):
        v=[w*scale//100 for w in code]
        for i,(j,k) in enumerate(charged30.PAIR if kind=='occupied' else leap30.PAIR):
            if j==k:v[i]-=8
        if accepts(v):return v
    raise ArithmeticError('No verified support')
