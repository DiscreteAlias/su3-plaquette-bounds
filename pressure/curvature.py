"""Rational checks for a finite-volume pressure curvature comparison."""
from collections import defaultdict
from fractions import Fraction as Q
from math import factorial, lcm, comb

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from pressure import half_steps, u6, floor_decimal, main as supporting_line

d = Q(2, 5)
A, B, C = -Q(547, 1000), Q(178, 100), Q(11, 200)
z, f = Q(3, 20), Q(2, 3)
P = [z**4, -4*z**3-z**4, 6*z**2+4*z**3, -4*z-6*z**2, 1+4*z, -1]
T = lcm(*(v.denominator for v in [A, B, d*C, Q(1,63)] + [f*v for v in P]))
N, J = 84, 26
S = 6**(J+5)*factorial(N)*factorial(J)*5**J


def walk():
    layers = [{(0,0): 1}]
    for i in range(N+J+5):
        assert sum((a+b+2)*(a+1)*(b+1)//2*v for (a,b),v in layers[-1].items()) == 6**i
        layer = defaultdict(int)
        for r,m in layers[-1].items():
            for s in half_steps(r):
                layer[s] += m
        layers.append(dict(layer))
    return layers


def product(a,b):
    out = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] += x*y
    return out


def moments(layers, r, weights, mult):
    # v[k][j] is S times the truncated order j coefficient of c_r^(k)(6+2x/5).
    numbers = [layer.get(r,0) for layer in layers]
    base = [6**(J+5-k)*sum(m*n for m,n in zip(weights,numbers[k:]))
            for k in range(J+6)]
    v = [[m*base[j+k] for j,m in enumerate(mult)] for k in range(6)]
    return v


def fundamental(a,b):
    for i,j in ((1,0),(-1,1),(0,-1)):
        if min(a+i,b+j)>=0:
            yield a+i,b+j


def finite(m, r):
    v = m[r]
    v0,v1,v2 = v[:3]
    # The fundamental times its dual. Repeated output labels count with multiplicity.
    neighbors=[(a,b) for i,j in fundamental(*r) for b,a in fundamental(j,i)]
    trace=[sum(m[s][0][j] for s in neighbors) for j in range(J+1)]
    inner = [int(T*A)*v0[j]+int(T*B)*v1[j]-int(T*Q(23,63))*v2[j]
             -int(T*Q(3,7))*v2[j]+int(T*Q(1,21))*trace[j]
             -sum(int(T*f*p)*a[j] for a,p in zip(v,P)) for j in range(J+1)]
    inner.append(0)
    for j in range(J+1):
        inner[j+1] -= int(T*d*C)*v0[j]
    g = product(v0,inner)
    for j,h in enumerate(product(v1,v1)):
        g[j] -= int(T*Q(40,63))*h
    # Every Bernstein coefficient is a lower-test candidate on [0,1].
    deg = len(g)-1
    scale = factorial(deg)
    h = [x*(scale//comb(deg,j))for j,x in enumerate(g)]
    lower = min(sum(comb(k,j)*h[j] for j in range(k+1)) for k in range(deg+1))
    return Q(lower,T*S*S*scale)


def spectral():
    # Error of each truncation, using exp(6.4)<3**7, exp(0.4)<3.
    e = 3*Q(6**(N+1),factorial(N+1))/(1-Q(6,N+2)) + 3**7*d**(J+1)/factorial(J+1)
    budget = abs(A) + B + d*C + 1 + Q(6,7) + sum(abs(p)*f for p in P)
    assert e*(2*3**7)*budget < Q(1,10**26)
    layers=walk()
    weights = [factorial(N)//factorial(i) for i in range(N+1)]
    mult = [(factorial(J)//factorial(j))*5**(J-j)*2**j for j in range(J+1)]
    m={(i,n-i):moments(layers,(i,n-i),weights,mult) for n in range(19) for i in range(n+1)}
    tests = [(finite(m,(i,n-i)),(i,n-i))for n in range(17)for i in range(n+1)]
    assert len(tests) == 153
    assert min(tests)[0] > Q(1,10**21)

    # Infinite tail.
    h = 17
    assert -P[5]*(h-4)/(6+d) >= P[4]
    assert f*((h-4)/(6+d)-P[4])*(h-3)*(h-2)/(6+d)**2-f*P[3]*(h-2)/(6+d) >= 1+f*P[2]+Q(3,7)
    coefficient=B-Q(40,63)/6-f*P[1]
    assert coefficient > 0 and A-C*d-f*P[0]+coefficient*h/(6+d)>0


def integrate(y, number=2048):
    step=d/number
    scale=10**18
    pressure=Q(0)
    minimum=Q(1)
    c=Q(16,3)
    for j in range(number):
        t=6+j*step
        a=4+14*(A-C*(t-6))
        b=-2+14*B-Q(23,6)*c/(t+step)
        # At fixed lower y, the surrogate slope is increasing on [y,1].
        assert b>0 and a+b*y>0 and 2*a+b*y>0
        raw=(c*y/(t+step))**2/(a+b*y)
        slope=Q(raw*scale//1,scale)
        pressure+=step*y+step**2*slope/2
        y+=slope*step
        minimum=min(minimum,slope)
    return minimum,pressure,y


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Use Python with assertions enabled.')
    supporting_line()
    spectral()
    print('Curvature spectrum PASS (153 finite labels plus the infinite tail)')
    slope,_,_ = integrate(Q('.42253173964998'))
    assert slope > Q('.02846929061614')
    print('Lower curvature with the vacuum estimate', floor_decimal(slope))
    slope,inc,_ = integrate(u6)
    assert slope > Q('.02917440848023') and inc > Q('.19183232080514')
    print('Lower curvature given the certificate at six', floor_decimal(slope))
    print('Pressure increment given the certificate at six', floor_decimal(inc))
    _,future,_ = integrate(Q('.5214'))
    assert future > Q('.211108')
    print('Pressure increment assuming u(6) >= 0.5214', floor_decimal(future))

