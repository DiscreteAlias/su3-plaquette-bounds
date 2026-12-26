"""Optional star parameter search. The fixed parameter list is in extra.txt."""
from build import *
from scipy.optimize import minimize
def next_cut(data, v):
    keys=data[0]
    def V(s):return v[keys[('old',s)]]
    q,o,a,h,f,U,Q,z,sigma=map(V,'q o a h f U Q z sigma'.split())
    p=1-4*q+o+a+2*h+3*f
    def ff(e,c,a,b):return sum(v[keys[(*flips(E,C,A,B),k)]] for E,C,A,B,k in it.product(e,c,a,b,range(4)))
    Ff=[1,2]
    af=4*ff(Ff,[0],Ff,[0])
    of=2*ff(Ff,Ff,[0],[0])
    g_,wt=zip(*[(key[1],v[j]) for key,j in keys.items() if key[0]=='cnt' and v[j]>0])
    i,j,k,ko,ka,k3,*_=np.array(g_,float).T
    wt=np.array(wt)
    import rows as st
    t,T,r,_,m,_,n,_,eta,w,*_=map(float,st.data(F(6),F(6)))
    L=3*t**5;H=t**4*(6*m+8*n);S=t**4
    def objective(par):
        x,y,c,g,al,ba,bc,theta,ge,ac=par
        d=1+x*i+y*j+c*k
        n0=i/np.where(i>0,d-x,1);na=j/np.where(j>0,d-y,1);nc=k/np.where(k>0,d-c,1)
        M=q-Q+x*sigma+2*y*af+2*c*of
        G=8*g*w*(p+r*z)+24*ge*w*U+2*(2*al*(L+H+ba*S)+ac*(L+H+bc*S))*sigma
        J=w*(g+ge*(i-1))**2*n0+al**2*(L+H+ba**2*S)*na+ac**2*(L+H+bc**2*S)*nc
        rho=max((g+2*ge)**2*w,16*ac**2*S*n/theta,18*max(al,ac)**2*t**5)
        mix=(rho*k3+18*al**2*ba**2*S*ka+2*ac**2*bc**2*S/(1-theta)*ko)*(n0+na+nc)/18
        return M-G+wt@(J+mix)
    start=[.3,.07,0,1.52,1.26,.54,.87,.28,.04,1.13]
    bounds=[(-.2499,6)]*3+[(0,6),(.01,6),(0,1.5),(0,1.5),(.001,.999),(0,6),(.01,6)]
    fit=minimize(objective,start,method='SLSQP',bounds=bounds,options={'maxiter':200,'ftol':1e-11})
    line='star:'+':'.join('%.5f'%u for u in fit.x)
    print('slack',fit.fun,line,flush=True)
    return fit.fun,line
if __name__=='__main__':
    import sys
    for i in range(int(sys.argv[1]) if len(sys.argv)>1 else 6):
        data=emit()
        make_dual(data)
        v=json.loads((here/'raw.json').read_text())
        slack,line=next_cut(data,v)
        if slack>=-1e-7: break
        with (here/'extra.txt').open('a') as out:print(line,file=out)
    else: make_dual(emit())
