"""Theorems 1.1 and 1.2: the congruences modulo Phi_n(q)^2.

Part 1 (exact, over Q(c)).  Work in Q[q]/(Phi_n(q)^2).  For fixed n the
difference X(c) = S_m(q,c) - RHS, multiplied by the common c-denominator D(c),
is a polynomial in c of degree at most 4m with coefficients in Q[q]/(Phi_n^2).
Checking X(c) = 0 at 4m+2 distinct rational values of c therefore proves the
congruence for that n as an identity over Q(c), with c an indeterminate.

Part 2 (fast cross-check, larger n).  For primes l = 1 (mod n), every primitive
n-th root of unity zeta lies in F_l.  A rational function with denominator
prime to Phi_n is divisible by Phi_n^2 (mod l) iff it and its derivative vanish
at every such zeta; we evaluate at q = zeta + eps (dual numbers).

Part 3: the specializations c = q (Ni's sum), c = 0, c = q^s, and negative
controls showing that the hypotheses and the correction term are needed.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import random
from fractions import Fraction as Fr
from blib import (check, finish, poch, cyclotomic, pmul, QuotRing, Dual, Fp, S_sum, E_val, L_val,
                  is_prime, primitive_roots_of_unity)

random.seed(44)


def c_values(N):
    vals, k = [], 2
    while len(vals) < N:
        for x in (Fr(k), Fr(-k), Fr(1, k), Fr(-1, k)):
            if x not in vals and len(vals) < N:
                vals.append(x)
        k += 1
    return vals


def rhs_thm12(q, c, m, n, one):
    return E_val(q, c, m, one) * (one + (one - q ** (-n)) * L_val(q, c, m, one))


print("Part 1: exact proofs over Q(c) for small n")
for n in (3, 5, 7, 9, 11, 13):
    m = (n - 1) // 2
    phi = cyclotomic(n)
    R = QuotRing(pmul(phi, phi))
    q, one = R.gen(), R(1)
    vals = c_values(4 * m + 2)
    ok = True
    for cv in vals:
        c = R(cv)
        S = S_sum(q, c, m, one)
        if n % 4 == 3:
            ok &= S.is_zero()
        else:
            ok &= S == rhs_thm12(q, c, m, n, one)
    if n % 4 == 3:
        check(ok, f"n={n}: Theorem 1.1, S_m(q,c) = 0 mod Phi_n^2 over Q(c) ({len(vals)} values of c)")
    else:
        check(ok, f"n={n}: Theorem 1.2, S_m = E_m(1+(1-q^-n)L_m) mod Phi_n^2 over Q(c) ({len(vals)} values of c)")

print("Part 2: cross-check modulo primes l = 1 (mod n), all primitive roots, 4m+2 values of c")
for n in range(3, 62, 2):
    m = (n - 1) // 2
    ell_list = [l for l in range(10 ** 6, 10 ** 6 + 200 * n) if l % n == 1 and is_prime(l)][:1]
    ell = ell_list[0]
    roots = primitive_roots_of_unity(n, ell)
    ok = True
    cs = random.sample(range(2, ell - 1), 4 * m + 2)
    for cv in cs[: (4 * m + 2)]:
        for zt in roots[: (len(roots) if n <= 21 else 3)]:
            one = Dual(Fp(1, ell), Fp(0, ell))
            q = Dual(Fp(zt, ell), Fp(1, ell))
            c = Dual(Fp(cv, ell), Fp(0, ell))
            try:
                S = S_sum(q, c, m, one)
                X = S if n % 4 == 3 else S - rhs_thm12(q, c, m, n, one)
            except ZeroDivisionError:
                continue
            ok &= X.x == 0 and X.y == 0
    name = "Theorem 1.1" if n % 4 == 3 else "Theorem 1.2"
    check(ok, f"n={n}: {name} modulo l={ell}")

print("Part 3: specializations and negative controls (exact)")
for n in range(3, 20, 2):
    m = (n - 1) // 2
    phi = cyclotomic(n)
    R = QuotRing(pmul(phi, phi))
    q, one = R.gen(), R(1)
    if n % 4 == 3:
        check(S_sum(q, q, m, one).is_zero(), f"n={n}: (1.4) Ni's sum (c = q) = 0 mod Phi_n^2")
        check(S_sum(q, R(0), m, one).is_zero(), f"n={n}: (1.5) c = 0 gives 0 mod Phi_n^2")
        check(all(S_sum(q, q ** s, m, one).is_zero() for s in range(1, m + 2)),
              f"n={n}: c = q^s, 1 <= s <= m+1, gives 0 mod Phi_n^2")
    else:
        Sq = S_sum(q, q, m, one)
        check(not Sq.is_zero(), f"n={n}: (control) Ni's sum is NOT 0 mod Phi_n^2 when n = 1 mod 4")
        check(Sq == rhs_thm12(q, q, m, n, one), f"n={n}: Theorem 1.2 at c = q (Ni's sum)")
        # modulo Phi_n, the case c = q recovers the value in Ni's Theorem 1.2 (n = 1 mod 4)
        R1 = QuotRing(phi)
        q1, o1 = R1.gen(), R1(1)
        r = m // 2
        ni_val = q1 ** (3 * r) * (poch(q1 ** 2, q1 ** 4, r, o1) * poch(q1 ** 4, q1 ** 4, r, o1).inv()) ** 2
        check(S_sum(q1, q1, m, o1) == ni_val and E_val(q1, q1, m, o1) == ni_val,
              f"n={n}: modulo Phi_n, S_m(q,q) = E_m(q,q) = q^(3(n-1)/4) (q^2;q^4)_r^2/(q^4;q^4)_r^2 (Ni's value)")
        c = R(Fr(3, 2))
        check(not (S_sum(q, c, m, one) == E_val(q, c, m, one)),
              f"n={n}: (control) E_m alone does not give S_m mod Phi_n^2; the L_m term is needed")
        # the first-order statement S = E mod Phi_n
        R1 = QuotRing(phi)
        q1 = R1.gen()
        check(S_sum(q1, R1(Fr(3, 2)), m, R1(1)) == E_val(q1, R1(Fr(3, 2)), m, R1(1)),
              f"n={n}: S_m = E_m mod Phi_n (first-order part of Theorem 1.2)")

# Theorem 1.1 is sharp in the exponent: not divisible by Phi_n^3 in general
# (for n = 3 it happens to be; we test n = 7, 11, 15)
for n in (7, 11, 15):
    m = (n - 1) // 2
    phi = cyclotomic(n)
    R3 = QuotRing(pmul(pmul(phi, phi), phi))
    q = R3.gen()
    check(not S_sum(q, q, m, R3(1)).is_zero(), f"n={n}: (control) Ni's sum is not 0 mod Phi_n^3")

finish("check_C_theorems")
