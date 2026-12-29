"""Exact supporting-line checks for the finite-volume Wilson pressure.

Use python3 -I -B -S pressure.py with assertions enabled. The pressure bound
uses the independent beta-six lower certificate specified in the proof.
"""
from fractions import Fraction as Q
from math import factorial

A = Q('0.0140566250707770')
B = Q('0.3788135617061990')
d = Q(2, 5)
u6 = Q('0.47341199936331')
target = Q('0.211108')


def half_steps(r):
    a, b = r
    for i, j in ((1,0),(-1,1),(0,-1),(-1,0),(1,-1),(0,1)):
        if a+i >= 0 and b+j >= 0:
            yield a+i, b+j


def coefficients(beta, n=54):
    # b is a sum of integer multiplicities times (beta/6)**j/j!
    q = beta/6
    scale = q.denominator**n * factorial(n)
    paths = {(0, 0): 1}
    result = {}
    for j in range(n+1):
        assert sum((a+1)*(b+1)*(a+b+2)//2*m
                   for (a,b), m in paths.items()) == 6**j
        term = q.numerator**j * q.denominator**(n-j) * (factorial(n)//factorial(j))
        forward = {}
        for r, m in paths.items():
            result[r] = result.get(r, 0) + m*term
            for s in half_steps(r):
                forward[s] = forward.get(s, 0) + m
        paths = forward
    assert beta < n+2
    error = beta**(n+1) / factorial(n+1) / (1 - beta/(n+2))
    return {r: Q(v, scale) for r, v in result.items()}, error


def log_lower(x, n=36):
    # 2 atanh((x-1)/(x+1)). Round its argument down on a decimal grid.
    assert x >= 1
    grid = 10**24
    z = Q((x-1)*grid//(x+1), grid)
    return 2*sum(z**(2*j+1)/(2*j+1) for j in range(n))


def floor_decimal(x, n=14):
    f = 10**n
    assert 0 < x < 1
    return '0.' + str(x*f//1).zfill(n)


def main():
    if not __debug__:
        raise SystemExit('Use Python with assertions enabled.')
    c, e = coefficients(Q(6))
    v, _ = coefficients(Q(6)+d)
    assert A > 0 and B > 0
    tested = 0
    for h in range(11):
        for b in range(h+1):
            r = h-b, b
            m_lo = sum(c[s] for s in half_steps(r))/(6*(c[r]+e))
            m_hi = sum(c[s]+e for s in half_steps(r))/(6*c[r])
            assert m_lo > Q('0.42253173964998')
            assert log_lower(v[r]/(c[r]+e)) > A + B*m_hi
            tested += 1
    slope = 6*log_lower(Q(16,15))
    assert slope > B and (slope-B)*Q(11,6) > A
    assert Q(11,6) > Q('0.42253173964998')
    assert tested == 66
    bound = (A + (B+d)*u6)/2
    assert bound > Q('0.19137815522468') > d*u6
    assert (A + (B+d)*Q('0.52407841234179'))/2 > target
    print('Pressure supporting line PASS (66 finite labels plus the Jensen tail)')
    print('Given u(6) >', u6, 'the pressure increment exceeds', floor_decimal(bound))
    print('A sufficient lower threshold for the requested increment is 0.52407841234179.')


if __name__ == '__main__':
    main()
