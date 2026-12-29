"""Orbit reduction of the full signed pencil. Sector coordinates are physical irreps."""
from signed29 import *
from time import time
def rev(t):
    u,v,a,b,c,d=t
    return v,u,b[::-1],a[::-1],d[::-1],c[::-1]
def sym(t):
    u,v,a,b,c,d=t
    return u,v,c,d,a,b
def orbit(t):
    for u in (t,rev(t),sym(t),sym(rev(t))):
        yield u
        yield tuple(e[::-1] for e in u)
class Wide(Model):
    def __init__(self):super().__init__(4)
    def build(self):
        start=time()
        for both in (False,True):
            U=defaultdict(list)
            for a,B,C in product(range(3),self.X,self.X if both else (Z,)):
                w=(a,*B,*C)
                for eta in S.sectors(w):U[eta].append(w)
            R=sorted(t for t in U if not both or t==min(orbit(t)))
            if both:assert len(U)==27336 and set(U)==set(q for t in R for q in orbit(t))
            print('geometry',both,len(U),len(R),Counter(k[0] for k in self.labels),flush=True)
            for idx,eta in enumerate(R):
                w=U[eta]
                for k in ([None] if both else self.oth):self.targets(k,eta,w)
                if idx%500==0:
                    print('built',idx,len(self.blocks),sum(len(z.diag)for _,_,z in self.blocks),sum(len(z.off)for _,_,z in self.blocks),round(time()-start,2),flush=True)
        print('wide',len(self.labels),len(self.lin),len(self.blocks),sum(len(z.diag)for _,_,z in self.blocks),sum(len(z.off)for _,_,z in self.blocks),max(len(z.diag) for _,_,z in self.blocks),flush=True)
        return self
