"""Lemma 3.2 and the derivative computations of Section 4, done exactly in the
cyclotomic field Q(zeta) = Q[x]/(Phi_n(x)).

The deformation parameter a is set to 1 + eps with eps^2 = 0 (dual numbers), so
each comparison checks both the value at a = 1 and the first a-derivative there.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import random
from fractions import Fraction as Fr
from blib import (check, finish, cyclotomic, QuotRing, Dual, poch, poch_list, F_sum, E_val, L_val, inv)

random.seed(7)


def rnd():
    while True:
        x = Fr(random.randint(-30, 30), random.randint(1, 13))
        if x not in (0, 1, -1):
            return x


def P_fun(a, z, m, one):
    Q = z * z
    return a ** m * z ** m * poch(z * inv(a), Q, m, one) * inv(poch(Q, Q, m, one))


def H_fun(a, z, c, m, one):
    Q = z * z
    s = one * 0
    for j in range(m + 1):
        num = poch(a * z, Q, j, one) * poch(a * z, Q, j, one) * poch(c, Q, j, one) * poch(-c, Q, j, one)
        den = poch(Q, Q, j, one) * poch(a * Q, Q, j, one) * poch(-a * Q, Q, j, one) * poch(c * c, Q, j, one)
        s = s + num * inv(den) * Q ** j
    return s


def W_fun(a, z, c, m, one):
    Q = z * z
    s = one * 0
    for j in range(m + 1):
        num = poch(z, Q, j, one) * poch(a * a * z, Q, j, one) * poch(c, Q, j, one) * poch(-c, Q, j, one)
        den = poch(Q, Q, j, one) * poch(a * Q, Q, j, one) * poch(-a * Q, Q, j, one) * poch(c * c, Q, j, one)
        s = s + num * inv(den) * Q ** j
    return s


def W_closed(a, z, c, m, one):
    """(4.2): Watson's evaluation for even m = 2r."""
    r = m // 2
    Q = z * z
    prod = one
    for h in range(r):
        prod = prod * (c * c - a * a * Q ** (2 * h + 2))
    return poch(Q, Q * Q, r, one) * prod * inv(poch(a * a * Q * Q, Q * Q, r, one) * poch(c * c * Q, Q * Q, r, one))


for n in range(3, 22, 2):
    m = (n - 1) // 2
    R = QuotRing(cyclotomic(n))
    z = R.gen()
    one = R(1)
    zero = R(0)
    Q = z * z
    check(Q ** (-m) == z, f"n={n}: Q^(-m) = zeta, where Q = zeta^2")

    # dual-number versions: a = 1 + eps
    D1 = Dual(one, zero)
    aD = Dual(one, one)
    zD = Dual(z, zero)
    ok37 = ok36 = okHW = okW = True
    for _ in range(2):
        c = R(rnd())
        cD = Dual(c, zero)
        # (3.7) is an exact identity in a; test at a random rational a and at a = 1 + eps
        a = R(rnd())
        ok37 &= F_sum(a, z, c, m, one) == P_fun(a, z, m, one) * H_fun(a, z, c, m, one)
        FD = F_sum(aD, zD, cD, m, D1)
        PH = P_fun(aD, zD, m, D1) * H_fun(aD, zD, cD, m, D1)
        ok37 &= FD.x == PH.x and FD.y == PH.y
        # (3.6) for all j at random a
        for j in range(m + 1):
            lhs = poch(Q * inv(a * z * Q ** j), Q, m, one)
            rhs = poch(z * inv(a), Q, m, one) * z ** j * poch(a * z, Q, j, one) * inv(poch(a * Q, Q, j, one))
            ok36 &= lhs == rhs
        # H - W = O((a-1)^2)
        HD, WD = H_fun(aD, zD, cD, m, D1), W_fun(aD, zD, cD, m, D1)
        okHW &= HD.x == WD.x and HD.y == WD.y
        # Watson: W vanishes for odd m; closed form (4.2) for even m (exact in a)
        if m % 2:
            okW &= W_fun(a, z, c, m, one).is_zero()
        else:
            okW &= W_fun(a, z, c, m, one) == W_closed(a, z, c, m, one)

        PW = P_fun(aD, zD, m, D1) * WD
        if m % 2:
            check(FD.x.is_zero() and FD.y.is_zero(),
                  f"n={n}, c={c.c[0]}: (4.1) F_m(1,zeta,c) = 0 and dF_m/da(1,zeta,c) = 0")
        else:
            E = E_val(z, c, m, one)
            L = L_val(z, c, m, one)
            check(PW.x == E, f"n={n}, c={c.c[0]}: P_m(1)W_m(1,c) = E_m(zeta,c)")
            check(PW.y == PW.x * L, f"n={n}, c={c.c[0]}: log-derivative of P_m W_m at a=1 equals L_m(zeta,c)")
            check(FD.y == E * L, f"n={n}, c={c.c[0]}: (4.3) dF_m/da(1,zeta,c) = E_m(zeta,c) L_m(zeta,c)")
    check(ok37, f"n={n}: (3.7) F_m(a,zeta,c) = P_m(a) H_m(a,c) (random a, and to first order at a=1)")
    check(ok36, f"n={n}: (3.6) for all j <= m")
    check(okHW, f"n={n}: H_m and W_m agree to first order at a = 1")
    check(okW, f"n={n}: Watson evaluation of W_m (" + ("vanishes, m odd" if m % 2 else "closed form (4.2), m even") + ")")

# (3.9): the elementary identity behind it
ok = True
for _ in range(50):
    a, x = rnd(), rnd()
    ok &= (1 - a * x) ** 2 - (1 - x) * (1 - a * a * x) == x * (a - 1) ** 2
check(ok, "(1-ax)^2 - (1-x)(1-a^2 x) = x(a-1)^2")

finish("check_B_roots_of_unity")
