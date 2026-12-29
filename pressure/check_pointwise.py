"""Exact checks for the finite-pressure reduction. No partition sums are evaluated."""
from fractions import Fraction as Q
from math import comb, factorial, lcm


# Ascending powers of h. Divide all coefficients by 10**18.
BETA = Q(32, 5)
WEIGHTS = {
    (BETA, 10): (
        1000199423349887984, 6409102126187633656, 20499586816404713327,
        43270708463814404786, 68536489736410153433, 93317947707392950358,
        109990658041161270221, 75369610693661612838, 18187089809060476355,
        68333121498789203770, 96636640528580762585,
    ),
    (Q(6), 10): (
        1000040583668792779, 6004607655447332442, 18018662036712843641,
        35817588529604372389, 53195685923079366592, 66252662785270635629,
        72402756074424771384, 51583797277116340800, 15834778429892100169,
        34527049846207766395, 48688873966001948884,
    ),
    (BETA, 18): (
        999999999825180039, 6399999995552364339, 20480000049916509549,
        43690667475517843732, 69905065022231012308, 89478450165763932314,
        95443724483895043508, 87263460579797534116, 69810443888887159963,
        49636904535432264849, 31769671982275086385, 18517707141140377057,
        9861375740572388515, 4747800001085650270, 2243751895783561475,
        1136527836725892988, 267592239086195291, 4001933733377550,
        187892778982887923,
    ),
    (Q(6), 18): (
        999999999958140147, 5999999998372514389, 18000000008959994646,
        36000000258299024020, 53999999919187119419, 64799989557398149643,
        64799992585268292060, 55543037887951422166, 41657299498634228830,
        27769754273111239558, 16661717566683472473, 9098026963267236361,
        4547399243974900493, 2066984906650410600, 901735201737741794,
        415513832047280506, 106594759578328395, 5629599985404730,
        55117406071071601,
    ),
}
# P(h) lies between (1-eps) exp(b*h) and (1+eps) exp(b*h).
# A partition-function ratio larger than barrier**1536 suffices.
PARAMETERS = {
    10: (Q(1, 2000), Q('1.236281397')),
    18: (Q(1, 4000000000), Q('1.235045734')),
}


def bernstein(a):
    """Power coefficients on [-1/2,1] to integral multiples of Bernstein ones."""
    n = len(a)-1
    # h = -1/2 + 3*t/2
    c = [3**i * sum(a[j] * comb(j, i) * (-1)**(j-i) / 2**j
                    for j in range(i, n+1)) for i in range(n+1)]
    b = [sum(c[i] * comb(k, i) / comb(n, i) for i in range(k+1))
         for k in range(n+1)]
    den = lcm(*(x.denominator for x in b))
    return tuple(x.numerator*(den//x.denominator) for x in b)


def prove_positive(b, depth=16):
    """Integer de Casteljau at t=1/2, both child vectors scaled by 2**n."""
    if min(b) > 0:
        return 1
    assert depth > 0 and b[0] > 0 and b[-1] > 0
    left, right = [], []
    while b:
        left.append(b[0] << (len(b)-1))
        right.append(b[-1] << (len(b)-1))
        b = [x+y for x, y in zip(b, b[1:])]
    return prove_positive(left, depth-1)+prove_positive(right[::-1], depth-1)


def weight_check(beta, coeffs, eps):
    n = 42
    assert 0 < beta < n+2 and 0 < eps < 1 and len(coeffs) <= n+1
    assert all(x > 0 for x in coeffs)
    approx = [Q(x, 10**18) for x in coeffs]+[Q(0)]*(n+1-len(coeffs))
    tail = beta**(n+1)/factorial(n+1)/(1-beta/(n+2))
    taylor = [beta**j/factorial(j) for j in range(n+1)]
    lo = [a-(1-eps)*t for a, t in zip(approx, taylor)]
    hi = [(1+eps)*t-a for a, t in zip(approx, taylor)]
    lo[0] -= (1-eps)*tail
    hi[0] -= (1+eps)*tail
    return tuple(prove_positive(bernstein(a)) for a in [lo, hi])


def main():
    if not __debug__:
        raise SystemExit('Enable assertions.')
    # 4^4 and 2 x 4^3 have 1536 and 768 plaquettes.
    n, m = 4, 2
    A = Q(n, n-m)**4
    assert A == 16 and (A-1)*n/m == 30 and 6*n**4 == 1536
    for d, (eps, barrier) in PARAMETERS.items():
        # Lower bound on log(barrier * (1-eps)/(1+eps)) by 2 atanh(z).
        x = barrier*(1-eps)/(1+eps)
        z = (x-1)/(x+1)
        assert 0 < z < 1
        assert 2*sum(z**k/k for k in range(1, 23, 2)) > Q('0.211108')
        for beta in [Q(6), BETA]:
            c = WEIGHTS[beta, d]
            assert len(c) == d+1
            leaves = weight_check(beta, c, eps)
            print(f'Degree {d}, beta {beta}, error < {eps}, subdivisions {leaves}')
    # A corrupted coefficient should fail even if all coefficients are positive.
    c = WEIGHTS[BETA, 18]
    try:
        weight_check(BETA, (2*c[0], *c[1:]), PARAMETERS[18][0])
    except AssertionError:
        pass
    else:
        raise AssertionError('Accepted the damaged polynomial.')
    print('Finite-pressure constants and weight enclosures PASS')


if __name__ == '__main__':
    main()
