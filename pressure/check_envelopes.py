"""Check constants in the four-dimensional pressure comparison."""
from collections import defaultdict
from fractions import Fraction as Q
from math import factorial


def haar_moments(n):
    """Return integrals of h^j, j=0,...,n, by the two fundamental tensor rules."""
    labels = {(0, 0): 1}
    for j in range(n+1):
        assert sum(m*(a+1)*(b+1)*(a+b+2)//2
                   for (a, b), m in labels.items()) == 6**j
        yield Q(labels.get((0, 0), 0), 6**j)
        if j == n:
            break
        new = defaultdict(int)
        for (a, b), m in labels.items():
            for i, k in ((1, 0), (-1, 1), (0, -1),
                         (0, 1), (1, -1), (-1, 0)):
                if a+i >= 0 and b+k >= 0:
                    new[a+i, b+k] += m
        labels = new


def taylor(x, moments):
    """Lower and upper bounds from nonnegative moments at most one."""
    n = len(moments)-1
    assert all(0 <= y <= 1 for y in moments)
    assert 0 <= x < n+2
    lo = sum(x**j * y / factorial(j) for j, y in enumerate(moments))
    tail = x**(n+1) / factorial(n+1) / (1-x/(n+2))
    return lo, lo+tail


def main():
    if not __debug__:
        raise SystemExit('Enable assertions.')
    b = Q(32, 5)
    h = list(haar_moments(80))
    assert h[:5] == [1, 0, Q(1, 18), Q(1, 108), Q(1, 108)]
    ones = [Q(1)]*len(h)
    low = Q('1.41000')
    high = Q('3.34058')
    edge = Q('3.36806')
    assert taylor(b, h)[0] > taylor(low, ones)[1]
    for exponent, bound in [(Q(3), high), (Q(64, 21), edge)]:
        assert taylor(exponent*b, h)[1] < taylor(exponent*bound, ones)[0]
    C = (edge + 3*high - 4*low)/2
    assert C == Q('3.87490')
    print('Volume error coefficient < 3.87490 at beta 6.4 for n >= 4')


if __name__ == '__main__':
    main()
