#!/usr/bin/env python3
"""Exact scalar checks for the SU(3) weighted path inequality at beta=6.

Run with Python 3.9+ and its standard library. The four probabilities below
are inputs to a conditional example. No previous model file is required.
This checks the coefficients and the finite inequality, not the analytic
transfer-matrix and reflection arguments or feasibility of the example.
"""
from collections import Counter
from fractions import Fraction as F
from math import factorial

ORDER = 112
MAX_DEGREE = 37
SCALE = 100000
T = 42253                         # lower bound for t, scaled
BASE = F("1.9436")                # degree >= 2 coefficient floor
MULT = 500
GAIN = F("12.15")
GAIN_INT = int(GAIN * SCALE)
VAC, FUND = (0, 0), (1, 0)
q, Q = F(".36"), F(".02")
b0, bF = F(".00501353770925"), F(".0000523323095")


def check(ok, what):
    if not ok:
        raise ArithmeticError(what)


def dim(label):
    p, q = label
    return (p+1)*(q+1)*(p+q+2)//2


def neighbors(label, dual):
    p, q = label[::-1] if dual else label
    for a, b in ((p+1, q), (p-1, q+1), (p, q-1)):
        if min(a, b) >= 0:
            yield (b, a) if dual else (a, b)


def walk():
    """Accumulate integer multiples of ORDER! for two Taylor sums."""
    den = factorial(ORDER)
    terms = Counter({VAC: 1})
    aa, ee = Counter(), Counter()
    for n in range(ORDER+1):
        check(sum(dim(r)*k for r, k in terms.items()) == 6**n, ("walk", n))
        unit = den // factorial(n)
        nxt = Counter()
        for r, k in terms.items():
            aa[r] += k*unit
            ee[r] += n*k*unit
            for dual in (False, True):
                for j in neighbors(r, dual):
                    nxt[j] += k
        terms = nxt
    first = F(6**(ORDER+1), ORDER+1)  # also scaled by ORDER!
    ta = first / (1 - F(6, ORDER+2))
    te = (ORDER+1)*first / (1 - F(6, ORDER+1))
    return aa, ee, ta, te


def floor_scaled(x):
    return (x*SCALE)//1


def ceil_scaled(x):
    return -floor_scaled(-x)


def parameters():
    a, e, ta, te = walk()
    lo = a[FUND] / (3*(a[VAC]+ta))
    hi = (a[FUND]+ta) / (3*a[VAC])
    check(F(T, SCALE) < lo < hi < F(".422531739650"), "t")
    nu_lo = lambda r: max(F(sum(r)), e[r] / (a[r]+ta))
    nu_hi = lambda r: (e[r]+te) / a[r]
    gap_lo = nu_lo(FUND)-6*hi
    gap_hi = nu_hi(FUND)-6*lo
    check(0 < gap_lo <= gap_hi, "derivative gap")
    check(F(".40972128200") < 72*lo**6 < 72*hi**6 < F(".40972128201"),
          "target")
    check(F(".48544515497") < lo+12*gap_lo*lo**6
          < hi+12*gap_hi*hi**6 < F(".48544515499"), "plaquette target")
    print("t and delta, displayed approximately:", float(lo), float(gap_lo/6))
    print("target 0.40972128200 < 72 t^6 < 0.40972128201")

    def row(r):
        ratios, means = [], []
        for dual in (False, True):
            # Common normalization A_0 cancels in lambda_R/lambda_J.
            js = list(neighbors(r, dual))
            check(sum(dim(j) for j in js) == 3*dim(r), ("fusion", r))
            up = [(a[r]+ta)*dim(j)/(dim(r)*a[j]) for j in js]
            ratios.extend(up)
            means.append(sum(F(dim(j), 3*dim(r))*u for j, u in zip(js, up)))
        charge = 0
        if sum(r) >= 2:
            charge = floor_scaled((nu_lo(r)-6*hi)/gap_hi - BASE)
            check(charge >= 0, ("negative charge", r))
        return (ceil_scaled(max(ratios)), ceil_scaled(max(means)),
                charge, int(r == VAC))

    rows = []
    for d in range(MAX_DEGREE+1):
        for b in range(d//2+1):
            label = d-b, b
            data = row(label)
            check(row(label[::-1]) == data, ("duality", label))
            rows.append(data)
    tail = floor_scaled((MAX_DEGREE+1-6*hi)/gap_hi - BASE)
    # A tail label implies at most three vacant edges, including the mark.
    check(tail >= 3*GAIN_INT, "tail")
    print("degree >= 38 charge floor:", F(tail, SCALE), ">= 3 x", GAIN)
    return rows, lo, gap_lo/6


def check_triples(rows):
    """No dominance pruning. Each row represents one conjugacy orbit."""
    count = 0
    numerator = MULT*36*T**3
    # The two legs can be exchanged. The middle link is distinguished.
    for ix, (ra, ma, ha, va) in enumerate(rows):
        for rb, mb, hb, vb in rows[ix:]:
            pair = ma*rb + mb*ra
            charge = ha+hb
            vacant = 1+va+vb
            for rc, mc, hc, vc in rows:
                v = vacant+vc
                # 500 p + H/V >= 12.15, cleared of all denominators.
                deficit = GAIN_INT*v - charge - hc
                if deficit > 0 and numerator*SCALE*v < deficit*pair*rc:
                    raise ArithmeticError(("bad path", ra, rb, rc, v))
            count += len(rows)
    n = len(rows)
    check(count == n*n*(n+1)//2, "triple count")
    print(n, "label orbits,", count, "path triples passed")
    # An independent simple cap when every label has degree <= 2.
    small = rows[:4]  # 1, fundamental pair, symmetric pair, adjoint
    rr, mm = max(x[0] for x in small), max(x[1] for x in small)
    c = F(18*T**3, rr**2*mm)
    check(c > F(".03572") and F(".03572")*b0 > bF, "six-label test")
    print("six-label test needs bF >=", float(F(".03572")*b0),
          "vs input", float(bF))


def example(t_lower, delta_lower):
    baseline = q + (BASE-1)*Q
    y = baseline + max(F(0), GAIN*b0 - MULT*bF)
    check(y == F(".4136203284173875"), "conditional y")
    check(t_lower + delta_lower*y > F(".48604386"), "conditional u")
    print("conditional y lower bound:", y, "=", float(y))
    print("conditional plaquette lower bound > 0.48604386")
    cap = (baseline + GAIN*b0 - F(".40972128201"))/MULT
    check(cap > F(".00006013"), "sensitivity")
    print("sufficient bF ceiling with q,Q,b0 fixed:", float(cap))
    print("PASS. No inference about the actual four probabilities.")


if __name__ == "__main__":
    check(GAIN*SCALE == GAIN_INT, "integral scaling")
    data, t_min, delta_min = parameters()
    check_triples(data)
    example(t_min, delta_min)
