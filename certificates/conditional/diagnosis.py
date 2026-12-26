"""Exact checks of all 6,400 conditional axial forms at one rational point."""
from origin import *
def signed_scan(d,x,rows=None):
    from itertools import combinations
    N=dot(d[4],x)
    def det(A):
        if len(A)==1:return A[0][0]
        return sum((-1)**j*c*det([t[:j]+t[j+1:] for t in A[1:]]) for j,c in enumerate(A[0]))
    subs=list(s for r in (2,3,4)for s in combinations(range(4),r))
    out={};examples=[]
    for i,j in product(range(4),repeat=2):
        bad=bb=one=0;by=Counter();w=[]
        for g,h in product(G,G):
            a=[[x[d[0][state('J',i,j,r,s,g,h)]] for s in range(4)]for r in range(4)]
            assert all(a[r][s]==a[s][r]>=0 for r,s in product(range(4),repeat=2))
            p=a[0][0];S=sum(a[0][1:]);O=sum(sum(r[1:])for r in a[1:])
            q=p-2*S+O
            if q<0:
                one+=1;w.append((q,g,h))
            if p*O<S**2:bb+=1
            fail=();minor=0
            for f in subs:
                z=det([[a[u][v]for v in f]for u in f])
                if z<0:
                    bad+=1;by[len(f)]+=1;fail=f;minor=z;break
            if rows is not None:
                rows.append((i,j,str(g),str(h),str(F(p,N)),str(F(S,N)),str(F(O,N)),str(F(q,N)),str(F(p*O-S*S,N*N)),str(fail),str(F(minor,N**len(fail)))))
        out[i,j]=(bad,bb,one)
        if w:
            q,g,h=min(w)
            examples.append((i,j,g,h,F(q,N)))
    print('Ordered axial failures by mark pair, entries are full, binary and direction (1,-1)',out)
    print('Ordered totals',list(map(sum,zip(*out.values()))))
    print('Most negative (1,-1) values by ordered pair',examples)
    return out,examples


def render(rows):
    import csv,io
    f=io.StringIO()
    writer=csv.writer(f,lineterminator='\n')
    writer.writerow(['parallel_i','parallel_j','g','h','p','S','O','p_minus_2S_plus_O','pO_minus_S_squared','first_negative_indices','negative_principal_minor'])
    writer.writerows(rows)
    return f.getvalue()
