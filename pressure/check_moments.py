"""Exact scalar checks and a cut enumeration for the two-copy argument."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, ceil


def cuts(n):
    return 6*n**3 + 4*n*n + 2*n + 3


def order(n, prefix=()):
    """Finish each transverse slice before its outgoing normal links."""
    d = len(prefix)
    if d < 4:
        for i in range(n):
            yield from order(n, prefix+(i,))
            for rest in product(range(n), repeat=3-d):
                yield prefix+(i,)+rest, d


def check_geometry(n):
    def shift(x, d):
        return x[:d]+((x[d]+1) % n,)+x[d+1:]
    ranks = {edge: i for i, edge in enumerate(order(n))}
    assert len(ranks) == 4*n**4
    events = [0]*(len(ranks)+1)
    internal = [0]*len(events)
    inside = halo = total = 0
    for x in product(range(n), repeat=4):
        for i in range(4):
            for j in range(i):
                links = [ranks[x, i], ranks[x, j], ranks[shift(x, i), j], ranks[shift(x, j), i]]
                events[min(links)] += 1
                events[max(links)+1] -= 1
                if x[i] < n-1 and x[j] < n-1:
                    inside += 1
                    internal[min(links)] += 1
                    internal[max(links)+1] -= 1
                halo += int(x[i] == 0)+int(x[j] == 0)
                total += 1
    live = peak = 0
    for value in events:
        live += value
        peak = max(peak, live)
    assert live == 0 and peak == cuts(n)
    live = open_peak = 0
    for value in internal:
        live += value
        open_peak = max(open_peak, live)
    assert live == 0 and open_peak == 3*n**3-n*n-n+2
    assert total == 6*n**4 and inside == 6*n*n*(n-1)**2
    assert total+halo-inside == 6*(4*n**3-n*n)
    assert total-inside == 6*(2*n**3-n*n)
    return peak


def log_lower(t):
    # log((1+t)/(1-t)) = 2 atanh(t). All further terms are positive.
    return 2*sum(t**j/j for j in range(1, 51, 2))


def certificate(n, b, i, j, k):
    """Sufficient even residual degree and an upper bound on per-endpoint error."""
    p, q = Q(i, 1000), Q(j, 1000)
    assert 0 < p < q < 1 and 2*p*p < 1 and k > 0
    alpha = 1-2*p*p
    z = (alpha+q*q)/(1-q*q)
    assert z > 1 and (z-alpha)/(z+1) == q*q
    gamma = 3*b*cuts(n)
    # lq and ld bound ell(q) and ell(q)-ell(p) from below, respectively.
    lq = log_lower(q)
    ld = log_lower((q-p)/(1-p*q))
    m = 2*ceil(max(2*p*gamma, (z*gamma+k)/lq, ((z-1)*gamma+k)/ld)/2)
    assert m >= 2*p*gamma and m*lq-z*gamma >= k
    assert m*ld-(z-1)*gamma >= k
    e_low = sum(Q(1, factorial(t)) for t in range(15))
    delta = 12/e_low**k
    a = (2*(4*n**4)+1)*(60*b)*delta
    assert 0 < delta < Q(1, 2) and 0 < a < 1
    return m, 4*m+24, 2*a/(1-a)


def checks():
    for x, y in product([Q(i, 16) for i in range(-16, 17)], repeat=2):
        assert 6*x+3 == 4*(x+Q(1, 2))**2 + 1-x*x-y*y + (1+2*x-3*x*x+y*y)
    for n, i, j, k, expected in (
        (4, 455, 486, 41, 35920), (6, 465, 482, 43, 110952), (8, 470, 483, 44, 252208)
    ):
        peak = check_geometry(n)
        m, degree, upper = certificate(n, Q(32, 5), i, j, k)
        assert 0 < upper < Q(1, 10**10) and degree == expected
        print(f'L={n}  peak={peak}  m={m}  D={degree}  error < 1e-10')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Use Python with assertions enabled.')
    checks()
