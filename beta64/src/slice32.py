"""Testing the pair reductions while withholding the simultaneous insertion tests."""
import erase32 as e
from erase32 import *
from graph19 import read
from upper19 import pd
from itertools import product
from math import lcm
def blocks(s):
    for r,d in product((1,3,5),(0,1,3,5)):
        yield (r,d),len(labels(r,d)),list(vectors(s,r,d))
def axial(s):
    seen=set()
    for (i,j),r in product(((1,2),(1,4)),(1,3,5)):
        M=[a for a in range(16)if not a&(i|j)]
        for d in M:
            for u,v in pairs(i,j,r):
                A=[]
                for k,a in enumerate(M):
                    for l,b in enumerate(M[:k+1]):
                        key=canon(r,d,i,j,a,b,u,v)
                        V=Counter({s.k['exchange31',key,0]:1})
                        if k!=l:V[s.k['exchange31',key,1]]=-1
                        A.append((k,l,V))
                sig=tuple(sorted(tuple(sorted(V.items()))for k,l,V in A))
                if sig in seen:continue
                seen.add(sig)
                yield (r,d,i,j,u,v),4,A
def matrix(n,A,z):
    P=[[0]*n for _ in range(n)]
    for k,l,R in A:P[k][l]=P[l][k]=sum(c*z[j]for j,c in R.items())
    return P
def test(s,z):
    for fam in (blocks,axial):
        ok=0;count=0;zero=0
        for _,n,A in fam(s):
            M=matrix(n,A,z);count+=1
            if all(M[i][j]==0 for i in range(n)for j in range(i)):
                assert all(M[i][i]>=0 for i in range(n))
                zero+=1
            elif pd(M):ok+=1
        print('exact matrices',fam.__name__,ok,'diagonal',zero,'of',count)
        if ok+zero<count:return False
    return True
def select(t):
    return t in ('tensor32.fund','tensor32.high','linked32')or t.startswith('erase32.')
def subset(s):
    return [i for i,t in enumerate(s.tags)if i<120089 or select(t)]
def verify(s,z):
    assert len(z)==len(s.k) and z[:41924]==read('witrich31')[:41924]
    assert all(type(v)is int and 0<=v<=l*z[s.one] for v,l in zip(z,s.limits))
    assert all(sum(a*z[j]for j,a in r.items())==0 for r in s.eq)
    assert all(sum(a*z[j]for j,a in s.rows[i].items())>=0 for i in subset(s))
    print('slice passes',len(subset(s)),sum(v!=0 for v in z[41924:]),'exchange components')
    return test(s,z)
