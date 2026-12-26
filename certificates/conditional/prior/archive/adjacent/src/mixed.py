#!/usr/bin/env python3
"""Rational check for a spatial SU(3) label model at beta=6.

Run with Python 3.9+ and the standard library. No input files. The labels are
induced by independent spatial plaquettes, not by the Wilson measure. The
check concerns vacant-source support rows for inserted labels of degree at
most 3, including the c=0 refinement, and their unweighted-leg axis-swap
versions with restrictions only on parallel crossing links. It makes no
claim about tests on nonvacant sources or the full Wilson inequality.

Each plaquette carries independent variables sigma in Z/3, with weights
(1,r,r), and H in the indicated high-label alphabet. For a positively
oriented edge, dualize H and negate sigma on negatively incident faces.
Add the four H labels componentwise. Add (0,0), (1,0) or (0,1) for the
sum of the four sigmas modulo 3. These are the edge's Dynkin labels.

If e=0 then all incident H are zero. For T=3 or its dual, shift sigma_i
by the appropriate unit. At e this creates T, at other edges of i it
makes a fundamental fusion move, and the probability ratio is at least
r if sigma_i=0 or 1 otherwise. For higher T replace H_i=0 by T (or its
dual), with ratio w_T and allowed highest-weight addition along i. These
maps are injective on the source, preserve spectators, and apply before
pushing the distribution to labels. The checks below bound the costs
paid by each such map. All inequalities use exact rational comparisons.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import factorial

VAC, FUND = (0, 0), (1, 0)
RHO = F(".065")
WEIGHTS = {VAC: F(1), (2, 0): F(".00075"), (1, 1): F(".0031"),
           (3, 0): F(".000001"), (2, 1): F(".000012")}
WEIGHTS.update({R[::-1]: x for R, x in WEIGHTS.items()})
INSERTIONS = [FUND, FUND[::-1]] + [T for T in WEIGHTS if T != VAC]
ORDER, SCALE = 96, 10**12


def check(ok, which):
    if not ok:
        raise ArithmeticError(which)


def down(x):
    return F((SCALE*x)//1, SCALE)


def up(x):
    return -down(-x)


def dim(R):
    p, q = R
    return (p+1)*(q+1)*(p+q+2)//2


def step(R, dual):
    p, q = R[::-1] if dual else R
    for a, b in ((p+1, q), (p-1, q+1), (p, q-1)):
        if min(a, b) >= 0:
            yield (b, a) if dual else (a, b)


@lru_cache(None)
def fusion(R, T):
    """Exact tensor multiplicities by recursive fundamental multiplication."""
    if T == VAC:
        return Counter({R: 1})
    p, q = T
    parent = (p-1, q) if p else (p, q-1)
    dual = not p
    out = Counter()
    for S, n in fusion(R, parent).items():
        for J in step(S, dual):
            out[J] += n
    for S in step(parent, dual):
        if S != T:
            out.subtract(fusion(R, S))
    check(all(v >= 0 for v in out.values()), ("negative multiplicity", R, T))
    check(sum(dim(J)*n for J, n in out.items()) == dim(R)*dim(T),
          ("fusion dimension", R, T))
    return +out


def taylor():
    """Bounds scaled by ORDER! for A=sum W_n/n!, B=sum n W_n/n!."""
    counts, a, b = Counter({VAC: 1}), Counter(), Counter()
    den = factorial(ORDER)
    for n in range(ORDER+1):
        check(sum(dim(R)*v for R, v in counts.items()) == 6**n, ("walk", n))
        nxt = Counter()
        scale = den // factorial(n)
        for R, v in counts.items():
            a[R] += v*scale
            b[R] += n*v*scale
            for dual in (False, True):
                for J in step(R, dual):
                    nxt[J] += v
        counts = nxt
    first = F(6**(ORDER+1), ORDER+1)
    return (a, b, first/(1-F(6, ORDER+2)),
            (ORDER+1)*first/(1-F(6, ORDER+1)))


A, B, TA, TB = taylor()
T_LO = A[FUND]/(3*(A[VAC]+TA))
T_HI = (A[FUND]+TA)/(3*A[VAC])
GAP_LO = B[FUND]/(A[FUND]+TA)-6*T_HI
GAP_HI = (B[FUND]+TB)/A[FUND]-6*T_LO
check(0 < GAP_LO <= GAP_HI, "derivative interval")


def g_bounds(R):
    if R == VAC:
        return F(0), F(0)
    if sum(R) == 1:
        return F(1), F(1)
    lo = B[R]/(A[R]+TA)-6*T_HI
    hi = (B[R]+TB)/A[R]-6*T_LO
    check(lo > 0, ("positive cost", R))
    return down(lo/GAP_HI), up(hi/GAP_LO)


def edge(n, fixed=0):
    """Sum n free face pairs, plus a specified Z/3 offset."""
    c = Counter({VAC: F(1)})
    z = sum(WEIGHTS.values())
    for _ in range(n):
        nxt = Counter()
        for (p, q), v in c.items():
            for (s, t), w in WEIGHTS.items():
                nxt[p+s, q+t] += v*w/z
        c = nxt
    # Nonconstant Fourier coefficient on Z/3 to the nth power.
    p = (1-((1-RHO)/(1+2*RHO))**n)/3
    result = Counter()
    for (s, t), v in c.items():
        for i, (a, b) in enumerate((VAC, FUND, FUND[::-1])):
            result[s+a, t+b] += v*(1-2*p if i == fixed else p)
    check(sum(result.values()) == 1, "edge normalization")
    check(max(map(sum, result)) == 3*n+1, "support degree")
    return result


def directed_low_degrees():
    # In the separate directed RP test the coefficient condition is
    # sum_{J in 3 times R} A_J / A_R >= 3t and its conjugate.
    # R=0 is an identity. The analytic high-degree argument gives 4/3
    # from degree 7 on, so this only checks the finite nonzero cases.
    lo = min(F(sum(A[J] for J in step((d-j, j), dual)), 1) /
             (A[d-j, j]+TA)
             for d in range(1, 7) for j in range(d+1)
             for dual in (False, True))
    check(lo > F(4, 3) > 3*T_HI, "directed low degrees")
    print("Degree 1 through 6 directed coefficients exceed 4/3 > 3t")


def objective():
    c = edge(4)
    q, Q = 1-c[VAC], 1-c[VAC]-2*c[FUND]
    lo = sum(v*g_bounds(R)[0] for R, v in c.items())
    hi = sum(v*g_bounds(R)[1] for R, v in c.items())
    check(F(".365986310394") < q < F(".365986310395"), "q")
    check(F(".018291965245") < Q < F(".018291965246"), "Q")
    check(F(".39123424458") < lo <= hi < F(".39123424460"), "y")
    check(hi < F(".409721282") < 72*T_LO**6, "strict separation")
    print("q, Q, y (approximations)", float(q), float(Q), float(hi))
    print("0.39123424458 < y < 0.39123424460 < 0.409721282 < 72t^6")


@lru_cache(None)
def factors(R, T):
    """Lower r,m, upper u for one oriented multiplication.

    u is the coefficient of the normalized character insertion after
    swapping axes. Reversing the orientation replaces T by its dual.
    """
    js = fusion(R, T)
    ratio = {J: F(A[R]*dim(J), dim(R))/(A[J]+TA) for J in js}
    r = max(ratio.values())
    m = sum(F(n*dim(J), dim(R)*dim(T))*ratio[J] for J, n in js.items())
    u = sum(n*(A[J]+TA) for J, n in js.items())/(dim(T)*A[R])
    check(0 < m <= r, ("bad orientation cost", R, T))
    return down(r), down(m), up(u)


def support_and_rotation(T):
    # A vacant mark implies H_i=0. Every remaining edge of i is then a
    # sum of at most three high face labels and one Z/3 residual.
    labels = [(d-j, j) for d in range(11) for j in range(d+1)]
    orientations = {T, T[::-1]}
    lam = (A[T]+TA)/(dim(T)*A[VAC])
    r0 = min(factors(R, U)[0] for R in labels for U in orientations)
    m0 = min(factors(R, U)[1] for R in labels for U in orientations)
    price = RHO if sum(T) == 1 else WEIGHTS[T]
    # Use the smaller m_a*m_b in place of (m_a*r_b+r_a*m_b)/2
    # throughout. Thus this also covers the c=0 two-leg improvement.
    pointwise = dim(T)**2*lam**3/(r0*m0**2)
    check(pointwise < price, ("harmonic path row", T))

    # Fix all face variables crossing the marked x plane. They determine
    # the parallel-edge spectators, including c. Given H_i=0 and sigma_i,
    # the two legs are independent sums of three remaining free face
    # pairs with fixed offsets ±sigma_i, also for L=4.
    gains = []
    for shift in (0, 1):
        ms, us = [], []
        for offset in {shift, (-shift) % 3}:
            leg = edge(3, offset)
            for U in orientations:
                ms.append(sum(v*factors(R, U)[1] for R, v in leg.items()))
                us.append(sum(v*factors(R, U)[2] for R, v in leg.items()))
        gain = dim(T)**2*lam*max(us)**2/(r0*min(ms)**2)
        local = F(1) if shift and sum(T) == 1 else price
        check(gain < local, ("axis-swap row", T, shift))
        gains.append(gain)
    print(T, "path, rotation for zero, nonzero spin (upper bounds, approx.)",
          *(float(x) for x in (pointwise, *gains)))


if __name__ == "__main__":
    directed_low_degrees()
    objective()
    for T in INSERTIONS:
        support_and_rotation(T)
    print("PASS for the specified vacant-source tests only.")
