"""Two PSD tests on the same amplitudes, ordered by (input,output) on one leg."""
from mixed22 import *
@lru_cache(None)
def layout(b):
 pairs=[(i,A)for i in range(b)for A in sorted({a for a,v in weights(b,i,i)})]
 lab=sorted({a for i,a in pairs})
 m=len(lab);n=len(pairs)
 assert (b,n,m) in ((3,5,4),(6,12,7))
 terms=[]
 for (i,A),(j,B) in product(pairs,repeat=2):
  terms.append((b*i+j,lab.index(A)*m+lab.index(B),weights(b,i,j)[A,B]))
 return pairs,n,m,terms
def dims(gr):
 _,b,src,dst,W=gr
 pairs,n,m,terms=layout(b)
 assert len(src)==b*b and len(dst)==m*m
 assert len(terms)==sum(map(len,W))
 for i,j,w in terms:assert W[i][j]==w
 return pairs,n,m,terms
def squares(V,n):
 assert len(V)==n and all(len(q)==n and all(type(x)is int for x in q)for q in V)
 return [sum(x*y for x,y in zip(u,v))for u,v in product(V,repeat=2)]
def pairrow(gr,rec):
 tag,b,src,dst,W=gr
 pairs,n,m,terms=dims(gr)
 v,h,c=rec
 assert len(c)==len(dst) and all(type(a)is int and a>0 for a in c)
 g=squares(v,b);s=squares(h,n)
 out=Counter()
 for j,a in zip(dst,c):out[j]+=a
 co=[6*t[int(y<0)]**2*y for y in g]
 for r,(i,j,w) in enumerate(terms):
  co[i]-=w[1]*(g[i]+s[r])**2/c[j]
 for q,h in zip(src,co):out[q]-=floor(h,10**11)
 return norm(out)
def imposegram(s,rec):
 L=list(mixed(s))
 for j,code in rec:
  assert type(j)is int and 0<=j<480
  s.ge('IOLeg.'+L[j][0],pairrow(L[j],code))
def feasible(gr,z,vec):
 _,b,src,dst,_=gr
 pairs,n,m,terms=dims(gr)
 assert len(vec)==n*n and all(type(v)is int for v in vec)
 D=10**24;V=10**15
 u=[0]*len(dst);A=[0]*(b*b);B=[]
 for (i,j,(w,h)),a in zip(terms,vec):
  u[j]+=a*a
  r=a*isqrt(z[src[i]]*z[dst[j]]*D**2*w.numerator//w.denominator)
  A[i]+=r;B.append(r)
 assert max(u)<=V**2
 assert all(z[src[i*b+j]]==z[src[j*b+i]] for i,j in product(range(b),repeat=2))
 assert all(z[dst[i*m+j]]==z[dst[j*m+i]] for i,j in product(range(m),repeat=2))
 def sym(y,d):return [[y[i*d+j]+y[j*d+i]for j in range(d)]for i in range(d)]
 P=[[z[src[i*b+j]]for j in range(b)]for i in range(b)]
 q,d=t[1].numerator,t[1].denominator
 S=[[d*d*y-6*D*V*q*q*P[i][j]for j,y in enumerate(row)]for i,row in enumerate(sym(A,b))]
 return pd(P) and pd(S) and pd(sym(B,n))
def verifyGram(s,z,dat):
 L=list(mixed(s))
 assert len(L)==len(dat)==480
 bad=[];holes=[]
 for j,(g,(mode,v))in enumerate(zip(L,dat)):
  if mode=='pass':assert feasible(g,z,v),j
  elif mode=='reject':
   row=pairrow(g,v)
   q=sum(c*z[i]for i,c in row.items() if c>0)
   p=-sum(c*z[i]for i,c in row.items() if c<0)
   assert p>q>0
   bad.append((F(p,q),j))
  else:assert mode=='?';holes.append(j)
 print('Pair Gram failures',len(bad),Counter(L[j][0]for _,j in bad),'open',len(holes),holes[:16],'peak',[(float(y),j)for y,j in sorted(bad,reverse=True)[:3]],flush=True)
 return bad,holes
