"""Exact separating directions for all failed two-by-two tests in the five new tables."""
from cuts import *
def violated(keys,point,verbose=False):
    from math import gcd
    out=[]
    for p,(name,A) in enumerate(configs(keys)):
        for i in range(len(A)):
            for j in range(i):
                a,b,c=point[A[i][i]],point[A[i][j]],point[A[j][j]]
                if b*b<=a*c:continue
                # Use (b,-a), reduced, or the equivalent rational secant at a=0.
                if a: u,v=b,-a
                else:u,v=c+1,-b
                d=gcd(u,v)
                w=[0]*len(A);w[i]=u//d;w[j]=v//d
                ensure(w[i]**2*a+2*w[i]*w[j]*b+w[j]**2*c<0,'minor cut')
                out.append(['M',p,w])
    if verbose:
        ensure(len(out)==1066,'minor count')
        print('Exact integer directions from all failed minors',len(out))
        n=point[keys['old','one']]
        def test(cols,a,b):
            r,s,t=[point[i]for i in cols]
            w=F(a*a*r-2*a*b*s+b*b*t,n)
            ensure(w<0,'small direction')
            print('Columns',cols,'integer direction',a,-b,'gives',w,float(w))
        g=(2,0,1,0)
        test([keys[state('J',0,0,i,j,g,g)]for i,j in ((1,1),(1,0),(0,0))],6,1)
        test([keys[state('X',0,1,i,j,3,1)]for i,j in ((1,1),(1,0),(0,0))],27,5)
        g,h=(2,0,0,1),(2,1,0,0)
        test([keys[state('J',i,j,0,1,s,t)] for i,j,s,t in ((1,1,g,g),(1,0,g,h),(0,0,h,h))],50,1)
    return out
if __name__=='__main__':
    d=build('RJ7xVDCU',prior(False),[])
    x=json.loads((here.parent/'results/point.json').read_text())
    v=violated(d[0],x,True)
    if len(sys.argv)>1:
        with open(sys.argv[1],'x')as f:json.dump(v,f)
