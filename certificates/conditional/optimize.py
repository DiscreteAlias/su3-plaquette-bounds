"""Optional numerical reoptimization of exactly the recorded sparse linear cuts."""
from status import *
import argparse
def main():
    from explore import solve,score,linear
    p=argparse.ArgumentParser()
    p.add_argument('--all-rows',action='store_true',help='Include zero-weight inequalities omitted during discovery')
    p.add_argument('--stage',choices=['first','refined','fifth','penultimate','last'],default='last')
    p.add_argument('--seconds',type=int,default=400)
    p.add_argument('--assemble',action='store_true')
    a=p.parse_args()
    d,B,mats,z=base()
    data=start400(d,mats)
    sel,z=rebuild(d,B,mats,data,proofs/(a.stage+'.json.gz'))
    if a.assemble:return
    result=solve(d,sub=None if a.all_rows else sel,timeout=a.seconds,eps=1e-9,opts={'presolve':'on','small_matrix_value':1.001e-12,'ipm_iteration_limit':130})
    x=result[0]
    test_dual(d,linear.dual(d,result))
    import numpy as np
    print('Numerical iterate only. New tests needed if any eigenvalue is negative.')
    score(B,x)
    print('Worst eigenvalue among all 400',min(np.linalg.eigvalsh(x[np.array(m)])[0]for m in data[1]))
    print('Worst signed cube eigenvalue',min(np.linalg.eigvalsh([[float(dot(a,x)) for a in r]for r in M])[0]for M in mats))
if __name__=='__main__':main()
