"""An exact supplement to curvature.py using the common color state."""
from collections import defaultdict
from fractions import Fraction as Q
from math import factorial, lcm, comb

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from pressure import half_steps, u6, floor_decimal

d = Q(2, 5)
# Scalars are A, B at six, C, f at six, slope of B, slope of f.
STATIC = tuple(map(Q, ('-0.6495','1.93','0.06','0.6','0','0')))
MOVING = tuple(map(Q, ('-0.65246','1.9355','0.019','0.528','-0.09','0.21')))
N, J, H = 90, 32, 20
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


P = [1, -1]
for z in [Q(-1, 8), Q(3, 8)]*2:
    P = product(P, [-z, Q(1)])


def dim(r):
    a, b = r
    return (a+1)*(b+1)*(a+b+2)//2


def casimir(r):
    a, b = r
    return Q(a*a+a*b+b*b+3*a+3*b, 3)


def shifts(r, sign):
    for i, j in ((1, 0), (-1, 1), (0, -1)):
        s = (r[0]+sign*i, r[1]+sign*j)
        if min(s) >= 0:
            yield s


def finite(v, r, params):
    A, B, C, f, slope_b, slope_f = params
    # The tested polynomial is b² c_r² times the proposed spectral slack.
    # Each summand has a coefficient and a product of two moment polynomials.
    v0, v1, v2 = v[r][:3]
    terms = [(A+Q(25,252), v0, v0), (B-Q(25,126), v0, v1),
             (-Q(25,63), v0, v2), (-Q(40,63), v1, v1),
             (-d*C, v0, [0]+v0)]
    for y, z in zip(P, v[r]):
        terms.append((-f*y, v0, z))
    if slope_b or slope_f:
        terms.append((d*slope_b, v0, [0]+v1))
        for y, z in zip(P, v[r]):
            terms.append((-d*slope_f*y, v0, [0]+z))
    for i in shifts(r, 1):
        for j in shifts(i, -1):
            terms.append((Q(11,756), v0, v[j][0]))
    for sign in (1, -1):
        group = list(shifts(r, sign))
        assert sum(dim(s) for s in group) == 3*dim(r)
        for s in group:
            terms.append((-Q(25*dim(r), 756*dim(s)), v[s][0], v[s][0]))
            for t in group:
                terms.append((Q(25,2268), v[s][0], v[t][0]))

    extra = Q(25,21)*casimir(r)
    assert (6+d)**2 * sum(abs(c) for c, _, _ in terms)+extra < 10000
    scale = lcm(extra.denominator, *(c.denominator for c, _, _ in terms))
    poly = [0]*(2*J+2)
    for c, x, y in terms:
        k = int(scale*c)
        assert k == scale*c
        for i, a in enumerate(product(x, y)):
            poly[i] += k*a
    # 25*b² = (30+2*x)^2
    poly = product(poly, [900, 120, 4])
    for j, a in enumerate(product(v0, v0)):
        poly[j] += 25*int(scale*extra)*a
    deg = len(poly)-1
    mult = factorial(deg)
    z = [y*(mult//comb(deg, j)) for j, y in enumerate(poly)]
    lo = min(sum(comb(k, j)*z[j] for j in range(k+1)) for k in range(deg+1))
    return Q(lo, 25*scale*S*S*mult)


def spectral(params=STATIC):
    A, B, C, f, slope_b, slope_f = params
    assert slope_b <= 0 and slope_f >= 0 and C > 0 and f > 0
    e = 3*Q(6**(N+1), factorial(N+1))/(1-Q(6,N+2)) + 3**7*d**(J+1)/factorial(J+1)
    assert 2*e*3**7*10000 < Q(1, 10**38)
    layers = walk()
    weights = [factorial(N)//factorial(i) for i in range(N+1)]
    mult = [(factorial(J)//factorial(j))*5**(J-j)*2**j for j in range(J+1)]
    v = {(i,n-i): moments(layers, (i,n-i), weights, mult)
         for n in range(H+2) for i in range(n+1)}
    tests = [finite(v, (i, n-i), params) for n in range(H) for i in range(n+1)]
    assert len(tests) == 210 and min(tests) > Q(1, 10**26)
    print('Common color spectrum PASS (210 finite labels)')

    # Infinite tail via successive falling-factorial bounds.
    q4 = (H-4)/(6+d)-P[4]
    q3 = q4*(H-3)/(6+d)-P[3]
    q2 = f*(q3*(H-2)/(6+d)-P[2])-Q(265,63)
    assert P[0] >= 0 and P[1] >= 0
    q1 = B+d*slope_b-Q(25,126)-Q(240,63*6)-(f+d*slope_f)*P[1]
    q0 = A-C*d+Q(25,252)-(f+d*slope_f)*P[0]
    assert min(q4, q3, q2, q1) > 0 and q0+q1*H/(6+d) > 0
    print('Common color tail PASS')


def integrate(number=4096, params=STATIC):
    A, B, C, f, slope_b, slope_f = params
    assert C > 0 and slope_b <= 0
    scale = 10**18
    step = d/number
    gain = Q(0)
    correction = Q(0)
    minimum = Q(1)
    c = Q(16,3)
    for j in range(number):
        t = 6+j*step
        a = 4+14*(A-C*(t-6))
        v = -2+14*(B+slope_b*(t-6))-Q(23,6)*c/(t+step)
        assert a < 0 < v
        raw = -4*a*(c/(t+step))**2/v**2
        slope = Q(raw*scale//1, scale)
        correction += step*gain+step**2*slope/2
        gain += slope*step
        minimum = min(minimum, slope)
    return minimum, gain, correction


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    spectral()
    minimum, gain, correction = integrate()
    right = d*gain-correction
    assert minimum > Q('0.03165775868505')
    assert Q('0.03165775868505') * Q('11.064')**2 > Q('3.87529')
    assert gain > Q('0.01320770370365')
    assert correction > Q('0.00267886966056')
    assert right > Q('0.00260421182089')
    assert d*u6+correction > Q('0.19204366940588')
    assert d*Q('0.521072826')+correction > Q('0.211108')
    assert Q('0.208503789')+right > Q('0.211108')
    assert Q('0.514562297')+gain > Q('0.527770')
    print('Lower curvature', floor_decimal(minimum))
    print('Increase in u', floor_decimal(gain))
    print('Extra pressure', floor_decimal(correction))
    print('Pressure increment given the certificate at six', floor_decimal(d*u6+correction))
    print('Additional correction at the right endpoint', floor_decimal(right))

    print('Comparison with coupling-dependent coefficients')
    spectral(MOVING)
    minimum, gain, correction = integrate(32768, MOVING)
    right = d*gain-correction
    assert minimum > Q('0.03179278621669')
    assert Q('0.03179278621669') * Q('11.04')**2 > Q('3.87495')
    assert gain > Q('0.01323806392584')
    assert correction > Q('0.00268359562888')
    assert right > Q('0.00261162994145')
    assert d*u6+correction > Q('0.19204839537420')
    assert d*Q('0.521061011')+correction > Q('0.211108')
    assert Q('0.208496371')+right > Q('0.211108')
    assert Q('0.514531937')+gain > Q('0.527770')
    print('Lower curvature', floor_decimal(minimum))
    print('Increase in u', floor_decimal(gain))
    print('Extra pressure', floor_decimal(correction))
    print('Pressure increment given the certificate at six', floor_decimal(d*u6+correction))
    print('Additional correction at the right endpoint', floor_decimal(right))
