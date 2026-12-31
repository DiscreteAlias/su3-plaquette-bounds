"""Directed six-face distribution checks on the grid of the complex moment proof."""
from functools import lru_cache
from fractions import Fraction as Q
import numpy as np
import tensor39 as t
import proved

if not __debug__:
    raise SystemExit("Enable assertions.")

D=10**51
K=t.K

def pairs(n):
    a,b=np.triu_indices(n)
    g=np.zeros((n,n),dtype=int)
    g[a,b]=g[b,a]=np.arange(len(a))
    return a,b,g

@lru_cache(None)
def orbits():
    a,b,g=pairs(13)
    flip=g[np.array(t.BAR)[a],np.array(t.BAR)[b]]
    # Common values for ordered 6-tuples. Permute the three pairs and conjugate.
    i,j,k=np.indices((91,)*3)
    def sort(i,j,k):
        lo=np.minimum(np.minimum(i,j),k)
        hi=np.maximum(np.maximum(i,j),k)
        return (91*lo+i+j+k-lo-hi)*91+hi
    r,idx=np.unique(np.minimum(sort(i,j,k),sort(flip[i],flip[j],flip[k])),return_inverse=True)
    assert np.array_equal(idx.ravel()[r],np.arange(len(r)))
    assert len(r)==65890
    return r,idx.reshape(91,91,91)

def matrix(F):
    a,b,g=pairs(F.shape[0])
    i,j,_=pairs(F.shape[1])
    return (F[a[:,None],i]*F[b[:,None],j]+(i!=j).astype(object)*F[a[:,None],j]*F[b[:,None],i])

def contract(F,X):
    # Inputs and outputs are values for ordered pairs. F already sums the two orientations.
    n,m=F.shape
    assert X.shape==(m,)*3
    a,b,g=pairs(m)
    A=(F@X[:,a,b])[:,g]
    B=(F@A.transpose(1,0,2).reshape(m,-1)).reshape(n,n,m)
    a,b,g=pairs(n)
    return (F@B[a,b].T)[:,g]

def total(X,u):
    a,b,_=pairs(len(u))
    v=u[a]*u[b]*(1+(a!=b))
    return ((X@v)@v)@v

def source(keys,p):
    proved.setkeys(keys)
    ix,n=proved.baseidx()
    mass=[v*(96//int(j)) for v,j in zip(p,n[:-1],strict=True)]+[0]
    assert len(p)==1523 and min(p)>=0 and sum(p)>0
    i,j,_=pairs(7)
    C=ix.reshape((7,)*6)[:,proved.bar].reshape(49,49,49)
    I=i*7+j
    assert np.array_equal(C,C.T) and np.array_equal(C,C.swapaxes(0,1))
    assert np.array_equal(C,C.reshape(7,7,49,49).swapaxes(0,1).reshape(C.shape))
    Y=np.array(mass,dtype=object)[C[np.ix_(I,I,I)]]
    assert total(Y,np.ones(7,dtype=object))==96*sum(p)
    R=t.characters()
    assert abs(R).max()<3*K
    A=contract(matrix(R),Y)
    d=(i>=5).astype(int)+(j>=5)
    parity=d[:,None,None]+d[None,:,None]+d
    assert not np.any(A[parity%2==1])
    A[(parity//2)%2==1]*=-1
    assert A[18,18,18]==96*sum(p)*K**6  # (3,3) in pair order, all six weights
    return A,96*sum(p)

def tables():
    F=np.array([t.point(i) for i in range(13)],dtype=object).T
    t.invertible(F)
    return matrix(F),np.max(abs(F),axis=0)+1

def compare(M,u,Y,unit,V):
    X=np.array(V,dtype=object)[orbits()[1]]
    res=Y*D-contract(M,X)*unit
    # Absolute telescoping bounds. Every node has an envelope at least K.
    err=6*((3*K)**5*D+total(abs(X),u)//K+1)*unit
    num=abs(res).max()+err
    den=K**6*D*unit
    guard=-(-(4**6*num*D)//den)
    assert type(num) is int and type(den) is int
    print("Six-face directed residual",float(Q(num,den)),"correction",guard/D,flush=True)
    return res,den,guard


def slices(V):
    """One matrix per orbit of four fixed faces, with all thirteen axial sites."""
    a,b,g=pairs(13)
    sites=np.array(t.orbit_data()[0])
    j=g[sites[:,0],sites[:,1]]
    k=g[sites[:,2],sites[:,3]]
    I=orbits()[1][j,k]
    return np.array(V,dtype=object)[I[:,g]]


def guesses(A,rotations):
    # Floating point proposes inverse factors only. Every factor is checked below.
    X=np.array(A,dtype=float)/float(D)
    d=np.sqrt(np.diagonal(X,axis1=1,axis2=2))
    H=X/d[:,:,None]/d[:,None,:]
    e,U=np.linalg.eigh(H)
    assert np.min(e)>0.
    Q=(U*np.sqrt(e)[:,None,:])@U.transpose(0,2,1)
    B=Q.copy()
    for _ in range(50):
        ix=np.flatnonzero(B.min(axis=(1,2))<.0108)
        if not len(ix):break
        C=B[ix]+1.5*(.012-B[ix]).clip(min=0.)
        L,_,R=np.linalg.svd(Q[ix]@C)
        B[ix]=Q[ix]@L@R
    for i,O in rotations:
        B[i]=Q[i]@(np.array(O,dtype=float)/1.e10)
    return Q,B,d


def positive(A,guard,rotations):
    _,B,d=guesses(A,rotations)
    T=np.linalg.inv(B)/d[:,None,:]
    f=10**18
    unit=D*f*f
    E=np.eye(13,dtype=object)*unit
    for i,(X,L) in enumerate(zip(A,T,strict=True)):
        G=np.array([[round(float(x)*f) for x in r]for r in L],dtype=object)
        # For any symmetric entrywise perturbation by at most guard, control
        # both the Gram error and the putative rectangular factor.
        S=X@G.T
        u=abs(G).sum(axis=1)
        err=int((abs(G@S-E)+guard*np.outer(u,u)).sum(axis=1).max())
        assert 0<=err<unit
        lo=(S-guard*u).min(axis=1)
        norm=(abs(S)+guard*u).sum(axis=1)
        assert np.all(lo*(unit-err)>norm*err),i
    return len(A)


def fourth(V,guard):
    """Bound the fourth trace moment after deleting the six incident weights."""
    _,_,g=pairs(13)
    X=np.array(V,dtype=object)[orbits()[1]]
    w=np.bincount(g.ravel()).astype(object)
    # Marginal over the other five sites, including the other member of this pair.
    y=((X@w)@w)[g].sum(axis=1)
    lo=hi=Q(0)
    err=13**5*guard
    for i,v in enumerate(y):
        _,z,z2,_,t2,_,_=t.point(i)
        # |chi|^2=(81 z^2+54 z+9)/16+t^2. Use the directed single-slot table.
        r=81*z2+54*z+9*K+16*t2
        assert r>151 and v>err
        lo+=(v-err)*Q(r-151,16*K)**2
        hi+=(v+err)*Q(r+151,16*K)**2
    lower,upper=lo/(sum(y)+13*err),hi/(sum(y)-13*err)
    assert Q('3.00254')<lower<=upper<Q('3.00256')
    print('Deleted fourth trace moment',float(lower),'PASS',flush=True)
    return lower,upper


def certify(keys,p,V,rotations):
    assert len(V)==65890 and all(type(x) is int for x in V)
    Y,unit=source(keys,p)
    M,u=tables()
    _,_,guard=compare(M,u,Y,unit,V)
    assert 0<guard*10**34<7*D and min(V)>guard
    assert positive(slices(V),guard,rotations)==2206
    print('All 65890 masses and 2206 conditional factorizations PASS',flush=True)
    return fourth(V,guard)
