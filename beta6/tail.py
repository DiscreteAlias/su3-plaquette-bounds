"""Tail estimates for the directed geometric mean bound. All inequalities rational."""
from fractions import Fraction as Q
import sys
from pathlib import Path
sys.path[:0] = [str(Path(__file__).resolve().parent),
                str(Path(__file__).resolve().parents[1]),
                str(Path(__file__).resolve().parents[1] / 'beta64' / 'src')]
from crossings import LOW, B
assert B == 6

from math import factorial as f
if not __debug__:raise SystemExit("Enable assertions")
x=Q(1)
H=400
L=8
g=Q(12,5)

def expt(u,N=30):
    # Return an upper bound of exp(u) for positive rational u.
    assert 0<=u<N+2
    return sum(u**k/f(k)for k in range(N+1))+u**(N+1)/f(N+1)/(1-u/(N+2))

def exlo(u,N=30):
    return sum(u**k/f(k)for k in range(N+1))

def tail():
    assert expt(6*x)<2187
    # Over all lifts, the leading terms are f_n. Write F for their total.
    # Endpoint A < 8 or C < 8, with negative A or C bounded separately.
    acc=1;miss=0
    for a in range(19):
        if a<L:miss+=acc
        acc*=x*(H-a)/((a+1)*(a+2))
    assert miss/acc<Q(15,100000)
    assert expt(3*x*x)<21
    assert 21*x**3*expt(x**3/(H+1))<22
    endpoint=2*(21*miss+22)/acc
    assert endpoint<Q('.0063')
    # Positive shift tail n^2 > g C, n >= 5. Mirror for negative shifts.
    def ratio(n):
        b=Q(n*n,1)/g
        a=max(n,H-b)
        r=1
        for j in range(min(n,10)):r*=x*(b+j+1)/((n-j)*(a-j+1))
        return r
    low=sum(ratio(n)for n in range(5,10))
    assert low<Q(1,10**8)
    large=1
    for j in range(10):
        large*=x*(1/g+Q(j+1,31**2))/((1-Q(j,31))*(1-Q(max(0,j-1),31)))
    assert max([ratio(n)for n in range(10,31)]+[large])<Q('.007')
    assert expt(x*x*(Q(1,L+1)+Q(1,H-L+1)+Q(1,6)))<Q('1.4')
    loss=endpoint+2*Q('1.4')*(low+Q('.007'))
    assert loss<Q('.026')
    print("Upper bound on omitted weight divided by F",float(loss))
    # Lower ratios C_{R_j,n}/C_{S,n} in the retained range.
    I0=sum(x**(2*k)/f(k)**2 for k in range(15))+x**30/f(15)**2/(1-x*x/16**2)
    assert I0<Q('2.51') and (1+x*x)/I0>Q('.85')
    assert (1+x*x/2)/expt(x*x/2)>Q('.85')
    bonus=Q('.85')/expt(x*x*(Q(1,L+1)+Q(1,H-L+1)))
    assert bonus>Q('.746')
    # Lower geometric mean of the dimension-normalized leading ratios.
    assert g*H<=(H//10)**2 and H//2-H//10==160
    assert exlo(Q('.876'))>g and exlo(Q(6))>401
    assert Q('.103')**2*g*160>4
    assert Q('.876')+Q('.103')+Q(60,402)<Q('1.13')
    base=Q(8,10)*Q(200,202)*Q(402,403)
    # At x=1 the comparison for v2/v3 costs one additional factor
    # (1+1/(h+2))**(D3-1), with D3-1 <= 1+2/(h+2).
    assert Q('1.13')+(1+Q(2,H+2))/(H+2)<Q('1.14')
    assert base/expt(Q('1.14'))>Q('.630')**3
    lower=(1-loss)*Q('.630')*bonus
    assert lower>Q('.45')
    print("Directed geometric mean for h>=400 exceeds",float(lower))
    # Height 400 tail for the individual retained supports.
    for k in range(10):
        assert x**(10-k)*Q(f(H-k)*f(k),f(H-10)*f(20-k))>1
    assert Q('.4225')*10/x>Q('4.19')
    assert Q('4.19')/4>Q('.308') and Q('4.19')*Q('.06')>Q('.23084')
    assert Q('4.19')*Q('.05')>Q('.08678')
    assert Q('4.19')*(1-Q(2*(H+2),3*(H+1)))>Q('.485')
    assert (Q(1,10)-Q(1,H))**2*H>=g
    assert Q(3,2)*Q(9,10)/(Q(1,10)+Q(2,H))>12
    assert (1-loss)*bonus*12*Q('.4225')/4>Q('.308')
    for j,out,b,a in LOW[2:]:
        assert Q(b)*Q("4.19")>Q(a)
    print("RETAINED AND GEOMETRIC TAIL PASS")
if __name__=='__main__':tail()
