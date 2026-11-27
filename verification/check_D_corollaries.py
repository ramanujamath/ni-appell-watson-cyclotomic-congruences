"""Corollaries 1.3, 5.1 and 5.2 (ordinary and weighted supercongruences mod p^2),
together with the q -> 1 calculus used in their proofs.

A_{i,j}(s) = (1/2)_{i+j} (1/2)_i (s/2)_j / ((i!)^2 j! (s)_j).

The derivative computation: put q = e^x, so that D = q d/dq becomes d/dx.  Each
q-integer [d]_q = 1 + q + ... + q^{d-1} has the exact expansion
    [d]_{e^x} = d + x * sum_{k<d} k + x^2/2 * sum_{k<d} k^2 + O(x^3),
and T_{i,j}(q,s) is q^{2i+2j} times a ratio of q-integers (the powers of 1-q
cancel).  This gives D^k G(1), k = 0, 1, 2, exactly.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from fractions import Fraction as Fr
from blib import check, finish, is_prime, cyclotomic, pderiv, peval


def rising(x, k):
    r = Fr(1)
    for h in range(k):
        r *= x + h
    return r


def fact(k):
    r = 1
    for h in range(2, k + 1):
        r *= h
    return r


def A(i, j, s):
    return rising(Fr(1, 2), i + j) * rising(Fr(1, 2), i) * rising(Fr(s, 2), j) / (
        fact(i) ** 2 * fact(j) * rising(Fr(s), j))


def P2(i, j, s):
    return (12 * i * i * j * j + 28 * i * i * j + 8 * i * i + 16 * i * j * j + 12 * i * j - 2 * i
            + 4 * s * j * j - 11 * j * j - 4 * s * j - j)


def vp(x, p):
    """p-adic valuation of a nonzero Fraction."""
    if x == 0:
        return 10 ** 9
    v, a, b = 0, x.numerator, x.denominator
    while a % p == 0:
        a //= p
        v += 1
    while b % p == 0:
        b //= p
        v -= 1
    return v


def T_exponents(i, j, s):
    """q-integer indices in numerator and denominator of T_{i,j}(q,s)."""
    num = [2 * h + 1 for h in range(i + j)] + [2 * h + 1 for h in range(i)] + [2 * s + 4 * h for h in range(j)]
    den = [2 * h + 2 for h in range(i)] * 2 + [4 * h + 4 for h in range(j)] + [2 * s + 2 * h for h in range(j)]
    return num, den


def series_qint(d):
    """[d]_{e^x} = a0 + a1 x + a2 x^2 + O(x^3)."""
    return (Fr(d), Fr(sum(range(d))), Fr(sum(k * k for k in range(d)), 2))


def smul(u, v):
    return (u[0] * v[0], u[0] * v[1] + u[1] * v[0], u[0] * v[2] + u[1] * v[1] + u[2] * v[0])


def sinv(u):
    a0 = u[0]
    b0 = 1 / a0
    b1 = -u[1] * b0 / a0
    b2 = -(u[1] * b1 + u[2] * b0) / a0
    return (b0, b1, b2)


def T_series(i, j, s):
    num, den = T_exponents(i, j, s)
    e = 2 * i + 2 * j  # q^e = e^{ex}
    r = (Fr(1), Fr(e), Fr(e * e, 2))
    for d in num:
        r = smul(r, series_qint(d))
    for d in den:
        r = smul(r, sinv(series_qint(d)))
    return r


# --- the elementary facts used in the proofs --------------------------------
ok1 = ok2 = True
for d in range(1, 60):
    a0, a1, a2 = series_qint(d)
    ok1 &= a1 / a0 == Fr(d - 1, 2)
    ok2 &= (2 * a2 / a0 - (a1 / a0) ** 2) == Fr(d * d - 1, 12)
check(ok1, "D log [d]_q at q=1 equals (d-1)/2 for d < 60")
check(ok2, "D^2 log [d]_q at q=1 equals (d^2-1)/12 for d < 60")

okc = True
for p in [x for x in range(3, 80) if is_prime(x)]:
    f = cyclotomic(p)
    okc &= peval(f, 1) == p and peval(pderiv(f), 1) == Fr(p * (p - 1), 2) \
        and peval(pderiv(pderiv(f)), 1) == Fr(p * (p - 1) * (p - 2), 3)
check(okc, "Phi_p(1) = p, Phi_p'(1) = p(p-1)/2, Phi_p''(1) = p(p-1)(p-2)/3 for primes p < 80")
check(Fr(3 * 2 * 1, 3) % 3 != 0, "Phi_3''(1) = 2 is not divisible by 3 (why Corollary 5.2 assumes p >= 7)")

ok52 = ok12 = okT1 = True
for i in range(0, 9):
    for j in range(0, 9):
        for s in range(1, 12):
            t0, t1, t2 = T_series(i, j, s)
            okT1 &= t0 == A(i, j, s)
            ok52 &= t1 / t0 == i + i * j + Fr(j, 2)
            dlog2 = 2 * t2 / t0 - (t1 / t0) ** 2
            ok12 &= 12 * dlog2 == (4 * i * i * j - 4 * i * i + 4 * i * j * j - 2 * i + 4 * s * j * j
                                    - 14 * j * j - 4 * s * j - j)
check(okT1, "T_{i,j}(1,s) = A_{i,j}(s)   (i, j <= 8, s <= 11)")
check(ok52, "(5.2) D log T_{i,j}(q,s) at q=1 equals i + ij + j/2")
check(ok12, "12 D^2 log T_{i,j}(q,s) at q=1 equals 4i^2j-4i^2+4ij^2-2i+4sj^2-14j^2-4sj-j")

# --- the congruences ----------------------------------------------------------
primes = [p for p in range(3, 90) if is_prime(p) and p % 4 == 3]
for p in primes:
    m = (p - 1) // 2
    ok13 = ok51 = ok53 = okD = True
    for s in range(1, m + 2):
        tab = [[A(i, j, s) for j in range(m + 1)] for i in range(m + 1)]
        S0 = sum(sum(r) for r in tab)
        S1 = sum(tab[i][j] * (2 * i * j + 2 * i + j) for i in range(m + 1) for j in range(m + 1))
        S2 = sum(tab[i][j] * P2(i, j, s) for i in range(m + 1) for j in range(m + 1))
        ok13 &= vp(S0, p) >= 2
        ok51 &= vp(S1, p) >= 2
        if p >= 7:
            ok53 &= vp(S2, p) >= 2
        if p <= 31:
            G = [Fr(0)] * 3
            for i in range(m + 1):
                for j in range(m + 1):
                    t = T_series(i, j, s)
                    G = [G[k] + t[k] for k in range(3)]
            DG, D2G = G[1], 2 * G[2]
            okD &= G[0] == S0 and 2 * DG == S1 and 12 * D2G == S2
    check(ok13, f"p={p}: Corollary 1.3, sum A_(i,j)(s) = 0 mod p^2 for all 1 <= s <= {m + 1}")
    check(ok51, f"p={p}: Corollary 5.1, sum (2ij+2i+j) A_(i,j)(s) = 0 mod p^2 for all s")
    if p >= 7:
        check(ok53, f"p={p}: Corollary 5.2, sum P2(i,j,s) A_(i,j)(s) = 0 mod p^2 for all s")
    if p <= 31:
        check(okD, f"p={p}: G(1), 2DG(1), 12D^2G(1) equal the three sums exactly (all s)")

# p = 3: report what actually happens for the second moment
m = 1
vals = [vp(sum(A(i, j, s) * P2(i, j, s) for i in range(2) for j in range(2)), 3) for s in (1, 2)]
check(min(vals) >= 2, f"p=3: the second-moment congruence (5.3) also holds (3-adic valuations {vals} for s = 1, 2), "
      "although the general argument does not cover p = 3")

# s outside the range: control
p, m = 7, 3
bad = [s for s in range(m + 2, 3 * p) if vp(sum(A(i, j, s) for i in range(m + 1) for j in range(m + 1)), p) < 2]
check(len(bad) > 0, f"p=7: (control) Corollary 1.3 fails for some s > m+1 (e.g. s in {bad[:4]}), so the range matters")

finish("check_D_corollaries")
