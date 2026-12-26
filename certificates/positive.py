from family import *
def testax(d,B,m,Ms,pt,shift):
    y=oldpsd(d,B,m,pt,shift)
    N=dot(d[4],pt)
    pivots=0
    for t in Ms:
        A=[[pt[j]for j in row]for row in t]
        for i in range(4):A[i][i]-=N*shift
        pivots+=pd(A)
    assert pivots==25600
    print('Full 6400 shifted pivots',pivots,'shift',shift,flush=True)
    return y
