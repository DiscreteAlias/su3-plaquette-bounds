"""Check the same 5898 joint blocks on the two prices while generating them."""
from wide29 import Wide as Earlier,product,Z,S,orbit,defaultdict
import verifyprice29 as cert
from graph19 import read
if not __debug__:raise SystemExit('Enable assertions')
class Wide(Earlier):
    def build(self):
        self.valid={}
        for h in (1,2):
            k,x=read('wide'+str(h)+'29')
            assert k==h and len(x)==1786 and all(type(v)is int for v in x)
            self.valid[h]=x
        size=diag=off=peak=0
        for both in (False,True):
            U=defaultdict(list)
            for a,B,C in product(range(3),self.X,self.X if both else (Z,)):
                w=(a,*B,*C)
                for eta in S.sectors(w):U[eta].append(w)
            R=sorted(t for t in U if not both or t==min(orbit(t)))
            if both:assert len(U)==27336 and set(U)==set(q for t in R for q in orbit(t))
            for idx,eta in enumerate(R):
                for k in ([None] if both else self.oth):
                    self.targets(k,eta,U[eta])
                    assert len(self.blocks)==1
                    tag,key,z=self.blocks.pop()
                    assert (tag,key)==(k,eta) and len(self.labels)<=1786
                    for x in self.valid.values():assert cert.checked_block(z,x)
                    size+=1;diag+=len(z.diag);off+=len(z.off);peak=max(peak,len(z.diag))
                if idx%500==0:print('streamed',both,idx,size,diag,off,flush=True)
        for x in self.valid.values():cert.check(self,x)
        assert (size,diag,off,peak)==(5898,307502,3124274,884)
        print('All streamed wide blocks checked twice',size,diag,off,peak,flush=True)
        return self
