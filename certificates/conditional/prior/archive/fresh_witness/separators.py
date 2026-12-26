"""Two necessary tests outside the 24 December Adjacent finite list.
Use python3 -B separators.py <unpacked archive directory>.
This standalone check uses no modules from that archive.
"""
from itertools import product
from pathlib import Path
from fractions import Fraction as F
import sys,json

def ensure(condition):
    if not condition:raise ArithmeticError('unexpected certificate result')

ROOT=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'deeper'/'reviewed'
B=range(2)
C=range(4)
T=list(product(B,repeat=3))
G=[u for u in product(C,repeat=4) if sum(u)==3]
rev=(0,2,1,3)
def share(a,b,t,u,v):
    return min((a,b,t,u,v),(a,b,t,u[::-1],v[::-1]),(b,a,t,v,u),(b,a,t,v[::-1],u[::-1]))
def tag(e,c,t,g):
    return min((e,c,t,g),(rev[e],rev[c],rev[t],(g[0],g[2],g[1],g[3])))
# Decode only the three needed pieces of the stated coordinate vector.
shared={};near={};square={}
for p in product(B,B,range(3),T,T):shared.setdefault(share(*p),7322+len(shared))
for e,c,g,t in product(C,C,G,C):near.setdefault(tag(e,c,t,g),6258+len(near))
for e,c,a,b,k in product(range(7),range(7),range(7),range(7),C):
    word=min((r[e],r[c],*sorted((r[a],r[b])),k) for r in [range(7),(0,2,1,4,3,5,6)])
    square.setdefault(word,len(square))
ensure((len(square),len(shared),len(near))==(2888,264,664))

def check(name):
    x=json.loads((ROOT/'results'/'bgcshrpwf'/(name+'.json')).read_text())
    ensure(len(x)==7586 and all(type(t)==int and t>=0 for t in x))
    z=x[2889]
    def moment(i,j):
        return F(sum(x[shared[share(e,c,t,u,v)]]*u[i]*v[j] for e,c,t,u,v in product(B,B,range(3),T,T)),z)
    # The two displacement vectors (2,-1) and (1,2) rotate by 90 degrees.
    # The indices below are 0-based.
    p,q=moment(1,2),moment(2,0)
    ensure(p!=q)
    print(name, 'parallel-pair equality violated')
    print('P(-1,0 and 1,-1 occupied)',p,float(p))
    print('P(0,-1 and 1,1 occupied)',q,float(q))
    print('difference second minus first',q-p,float(q-p))
    # On e = minus, c = plus and k=2, let A and B be the two diagonal
    # masses of the single-leg reflection block on labels 0 and plus.
    # For each other spectator class j, use the nonnegative quadratic
    # form with direction (alpha_j,-1), divided by alpha_j.
    gH,gm,gp=(2,0,0,1),(2,0,1,0),(2,1,0,0)
    def n(t,g):return F(x[near[tag(2,1,t,g)]],z)
    def m(t,b):return F(x[square[(1,2,*sorted((rev[t],rev[b])),2)]],z)
    for t in (0,1):ensure(sum(n(t,g) for g in (gH,gm,gp))==m(t,t))
    lhs=12*m(0,1)
    rhs=12*n(0,gH)+3*n(1,gH)+n(0,gm)+36*n(1,gm)+36*n(0,gp)+n(1,gp)
    if name=='strong':ensure(lhs>rhs)
    print(name, 'signed leg comparison, LHS <= RHS')
    print('LHS/12',lhs/12,float(lhs/12))
    print('RHS/12',rhs/12,float(rhs/12))
    print('excess/12',(lhs-rhs)/12,float((lhs-rhs)/12))
for s in ['strong','point']:check(s)
