"""Independent checks of the weighted-path numerical rows at beta = 6.

Only Python's standard library is needed. This uses Weyl integration, not
tensor-walk Taylor coefficients. It checks scalar claims, not transfer or RP.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from typing import NamedTuple

N = 80
UNIT = factorial(N)
SCALE = UNIT**6
GRID = 100_000
T = 42_253
ZERO = (0, 0)
THREE = (1, 0)
BASE = F("1.9436")


def require(cond, reason):
    if not cond:
        raise ArithmeticError(reason)


def dim(x):
    p, q = x
    return (p+1)*(q+1)*(p+q+2)//2


def shifts(x, sign):
    p, q = x
    return [(a, b) for a, b in ((p+sign, q), (p-sign, q+sign), (p, q-sign))
            if a >= 0 and b >= 0]


# For each torus variable z replace both exp(z), exp(z^-1) by their order-N
# Taylor sums. On the unit circle both exponentials and truncated sums have
# modulus <= 3. Each omitted tail is <= 2/(N+1)!. Telescoping the six factors
# and using integral |chi_R| <= 1 yields the following scaled absolute error.
ERR = (6*3**5*2*SCALE + factorial(N+1)-1)//factorial(N+1)
exp_num = [UNIT//factorial(j) for j in range(N+1)]
coef = [sum(exp_num[j]*exp_num[j+h] for j in range(N+1-h))
        for h in range(N+1)] + [0, 0]


@lru_cache(None)
def chi(x):
    # For highest partition (p+q,q,0), sum the U(3) Weyl determinants over
    # determinant shifts k. The bottom row vanishes at k < -N and the first
    # row vanishes at k > N-p-q. coef is symmetric under h -> -h.
    p, q = x
    value = 0
    for k in range(-N, N-p-q+1):
        a = p+q+k
        b = q+k
        f = coef[abs(a)]
        g = coef[abs(a+1)]
        h = coef[abs(a+2)]
        i = coef[abs(b-1)]
        j = coef[abs(b)]
        l = coef[abs(b+1)]
        m = coef[abs(k-2)]
        n = coef[abs(k-1)]
        o = coef[abs(k)]
        value += f*(j*o-l*n) + g*(l*m-i*o) + h*(i*n-j*m)
    require(value > ERR, ("denominator", x))
    return value


def nu(x, direction):
    # At beta=6, beta*d/dbeta multiplies the exponential by chi_3+chi_3bar.
    return F(sum(chi(y) + direction*ERR for s in (-1, 1) for y in shifts(x, s)),
             chi(x)-direction*ERR)


tlo = F(chi(THREE)-ERR, 3*(chi(ZERO)+ERR))
thi = F(chi(THREE)+ERR, 3*(chi(ZERO)-ERR))
dlo = nu(THREE, -1)/6 - thi
dhi = nu(THREE, 1)/6 - tlo
require(F(T, GRID) < tlo < thi and 0 < dlo < dhi, "lower bounds")
require(F(".40972128200") < 72*tlo**6 < 72*thi**6 < F(".40972128201"), "y target")
require(F(".48544515497") < tlo+72*dlo*tlo**6 < thi+72*dhi*thi**6
        < F(".48544515499"), "u target")


class Row(NamedTuple):
    label: tuple
    r: int
    m: int
    f: int
    vac: int


def ceil_scaled(z):
    return -((-z*GRID)//1)


def row(x):
    ratios, means = [], []
    for sign in (-1, 1):
        mean = 0
        for y in shifts(x, sign):
            ratio = F((chi(x)+ERR)*dim(y), (chi(y)-ERR)*dim(x))
            ratios.append(ratio)
            mean += F(dim(y), 3*dim(x))*ratio
        means.append(mean)
    f = 0
    if sum(x) >= 2:
        f = (((nu(x, -1)/6-thi)/dhi-BASE)*GRID)//1
        require(f >= 0, ("derivative", x))
    return Row(x, ceil_scaled(max(ratios)), ceil_scaled(max(means)),
               f, int(x == ZERO))


def rows_to(max_degree):
    output = []
    for degree in range(max_degree+1):
        for q in range(degree//2+1):
            x = (degree-q, q)
            value = row(x)
            require(value[1:] == row(x[::-1])[1:], ("conjugation", x))
            output.append(value)
    return output


def dominates(y, x):
    # Any replacement preserving vacancy, increasing r,m and decreasing f
    # makes either test at least as difficult. Resolve ties lexicographically.
    return (x.vac == y.vac and y.r >= x.r and y.m >= x.m and y.f <= x.f
            and (x[1:] != y[1:] or y.label < x.label))


def check(all_rows, max_degree, gain, mult, use_min, expected_y):
    span = [z for z in all_rows if sum(z.label) <= max_degree]
    active = [x for x in span if not any(dominates(y, x) for y in span)]
    for x in span:
        require(x in active or any(dominates(y, x) for y in active),
                ("dominance", x))
    tail = (((F(max_degree+1, 6)-thi)/dhi - BASE)*GRID)//1
    gain = F(gain)
    G = int(GRID*gain)
    require(tail >= 3*G and GRID*gain == G, ("tail", tail))
    numerator = mult*36*T**3*GRID
    # For either rule the scaled bound is numerator/denominator + f/V.
    # The table stores the two possible two-link prices at scale GRID^2.
    costs = [[min(x.m*c.r, x.r*c.m) if use_min else x.m*c.r
              for x in active] for c in active]
    best_n, best_d, argmin = 10**20, 1, None
    for c, cc in zip(active, costs):
        for i, a in enumerate(active):
            for j in range(i+1):
                b = active[j]
                v = 1+a.vac+b.vac+c.vac
                debt = a.f+b.f+c.f
                denom = a.r*cc[j] + b.r*cc[i]
                if numerator*v < (G*v-debt)*denom:
                    raise ArithmeticError(("triple", a, b, c))
                n, d = numerator*v+debt*denom, v*denom
                if n*best_d < best_n*d:
                    best_n, best_d = n, d
                    argmin = a.label, b.label, c.label
    b0, bf = F(".00501353770925"), F(".0000523323095")
    y = F(".36") + F(".9436")*F(".02") + gain*b0-mult*bf
    require(y == F(expected_y) and y > 72*thi**6, ("example", y))
    size = len(span)
    print("max degree", max_degree, "rows", size, "active", len(active),
          "triples covered", size*size*(size+1)//2, "tail", F(tail, GRID))
    print("min across finite set", float(F(best_n, best_d*GRID)), argmin)
    print("y", float(y), "u", float(tlo+dlo*y),
          "bF threshold", float(bf+(y-72*thi**6)/mult))


if __name__ == "__main__":
    tab = rows_to(59)
    small = [x for x in tab if sum(x.label) <= 2]
    p = min(F(36*T**3, (a.r*b.m+b.r*a.m)*c.r)
            for a in small for b in small for c in small)
    require(p > F(".03572"), "six-label bound")
    print("t", float(tlo), "delta", float(dlo), "small-label p", float(p))
    check(tab, 37, "12.15", 500, False, ".4136203284173875")
    check(tab, 46, "15.15", 500, True, ".4286609415451375")
    check(tab, 59, "20", 860, True, ".434136968015")
    print("Independent scalar checks passed")
