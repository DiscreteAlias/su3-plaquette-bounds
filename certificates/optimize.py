"""Repeat one free-marginal LP solve with the archived directions and price rows."""
from proof import *
import argparse
def model(level):
    for a in stages(level,fast=True):pass
    return a
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--stage',type=int,choices=range(1,6),default=5)
    p.add_argument('--seconds',type=int,default=620)
    p.add_argument('--all-rows',action='store_true')
    p.add_argument('--assemble',action='store_true')
    a=p.parse_args()
    level,d,B,m,ms,data,y,sel,z=model(a.stage)
    if a.assemble:return
    from explore import solve,linear
    import numpy as np
    res=solve(d,sub=None if a.all_rows else sel,timeout=a.seconds,eps=3e-10,
              opts={'presolve':'on','small_matrix_value':1.001e-12,'ipm_iteration_limit':125})
    x=res[0]
    print('Numerical y',x[d[0]['y',]],'lowest coordinate',x.min())
    print('Smallest eigenvalue among ordered conditional matrices',np.linalg.eigvalsh(x[np.asarray(ms)]).min())
    den,b,w=linear.dual(d,res)
    proposed=[int(den),int(b),{str(i):int(a) for i,a in w.items()}]
    tab=tables(d)
    lower=max(sharpen(d,proposed,tab),debited(d,tab,proposed))
    print('Rechecked y bound',exact_digits(lower,16))
if __name__=='__main__':main()
