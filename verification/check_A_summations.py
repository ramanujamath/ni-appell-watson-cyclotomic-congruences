"""Section 2 and Lemma 3.1: the two terminating summations and the exact
evaluation of the deformed sum F_m(q^{-n}, q, c).

All identities are identities of rational functions.  They are tested exactly
(with Fractions) at many rational parameter values; a nonzero rational function
of bounded degree cannot vanish at all of them.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import random
from fractions import Fraction as Fr
from blib import check, finish, poch, F_sum, E_val

random.seed(20261127)


def rnd():
    while True:
        x = Fr(random.randint(-40, 40), random.randint(1, 23))
        if x not in (0, 1, -1):
            return x


print("(2.1) terminating q-Chu-Vandermonde")
ok = True
for _ in range(60):
    Q, b, C = rnd(), rnd(), rnd()
    for M in range(0, 7):
        try:
            lhs = sum(poch(Q ** (-M), Q, k) * poch(b, Q, k) / (poch(Q, Q, k) * poch(C, Q, k)) * Q ** k
                      for k in range(M + 1))
            rhs = b ** M * poch(C / b, Q, M) / poch(C, Q, M)
        except ZeroDivisionError:
            continue
        ok &= lhs == rhs
check(ok, "(2.1) holds at 60 random rational (Q, b, C) and all M <= 6")

print("(2.2) terminating q-Watson (Andrews)")
ok = True
for _ in range(60):
    Q, A, c = rnd(), rnd(), rnd()
    for M in range(0, 8):
        try:
            lhs = sum(poch(Q ** (-M), Q, k) * poch(A * A * Q ** (M + 1), Q, k) * poch(c, Q, k) * poch(-c, Q, k)
                      / (poch(Q, Q, k) * poch(A * Q, Q, k) * poch(-A * Q, Q, k) * poch(c * c, Q, k)) * Q ** k
                      for k in range(M + 1))
            if M % 2:
                rhs = 0
            else:
                rhs = c ** M * poch(Q, Q * Q, M // 2) * poch(A * A * Q * Q / (c * c), Q * Q, M // 2) / (
                    poch(A * A * Q * Q, Q * Q, M // 2) * poch(c * c * Q, Q * Q, M // 2))
        except ZeroDivisionError:
            continue
        ok &= lhs == rhs
check(ok, "(2.2) holds at 60 random rational (Q, A, c) and all M <= 7 (zero for odd M)")

ok = True
for _ in range(40):
    Q, A, c = rnd(), rnd(), rnd()
    for r in range(0, 6):
        lhs = c ** (2 * r) * poch(A * A * Q * Q / (c * c), Q * Q, r)
        rhs = 1
        for h in range(r):
            rhs *= c * c - A * A * Q ** (2 * h + 2)
        ok &= lhs == rhs
check(ok, "(2.3) c^{2r}(A^2Q^2/c^2;Q^2)_r = prod_h (c^2 - A^2 Q^{2h+2})")

print("Lemma 3.1 and its proof")
for n in range(3, 24, 2):
    m = (n - 1) // 2
    ok_lem, ok34, ok35 = True, True, True
    for _ in range(4):
        q, c = rnd(), rnd()
        Q = q * q
        val = F_sum(q ** (-n), q, c, m)
        target = 0 if m % 2 else E_val(q, c, m)
        ok_lem &= val == target
        # (3.4): q^{m-j}(q;Q)_{m-j}/(Q;Q)_{m-j} = q^m (q;Q)_m (Q^{-m};Q)_j / ((Q;Q)_m (q^{2-n};Q)_j)
        for j in range(m + 1):
            l = q ** (m - j) * poch(q, Q, m - j) / poch(Q, Q, m - j)
            r = q ** m * poch(q, Q, m) * poch(Q ** (-m), Q, j) / (poch(Q, Q, m) * poch(q ** (2 - n), Q, j))
            ok34 &= l == r
        # (3.5)
        rhs = q ** m * poch(q, Q, m) / poch(Q, Q, m) * sum(
            poch(Q ** (-m), Q, j) * poch(q ** (1 - n), Q, j) * poch(c, Q, j) * poch(-c, Q, j)
            / (poch(Q, Q, j) * poch(q ** (2 - n), Q, j) * poch(-q ** (2 - n), Q, j) * poch(c * c, Q, j)) * Q ** j
            for j in range(m + 1))
        ok35 &= val == rhs
    check(ok34, f"n={n}: reversal identity (3.4) for all j")
    check(ok35, f"n={n}: single-sum form (3.5) of F_m(q^-n,q,c)")
    check(ok_lem, f"n={n} (m={m}, {'odd' if m % 2 else 'even'}): Lemma 3.1, F_m(q^-n,q,c) = "
          + ("0" if m % 2 else "E_m(q,c)") + " at 4 random rational (q,c)")

finish("check_A_summations")
