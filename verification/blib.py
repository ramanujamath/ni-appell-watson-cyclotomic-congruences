"""Shared helpers for the verification scripts (Python standard library only).

Contents
--------
* check / finish        : uniform reporting.
* polynomial arithmetic over Q (lists of Fractions, index = degree).
* cyclotomic(n)         : the n-th cyclotomic polynomial over Z.
* QuotRing(g)           : exact arithmetic in Q[q]/(g) for any monic g; an element
                          is invertible iff it is coprime to g.  With g = Phi_n^2 the
                          ring is R_n / Phi_n^2 R_n restricted to elements whose
                          denominators are prime to Phi_n, so "x == 0 in QuotRing(Phi_n^2)"
                          is exactly "x = 0 (mod Phi_n(q)^2)".
* Dual                  : first-order dual numbers x + y*eps over any ring, used to
                          take exact first derivatives.
* the sums S_m, F_m, E_m, L_m, P_m, W_m, H_m of the paper, written once and
  evaluated over whatever ring their arguments live in.
"""

import sys
from fractions import Fraction

_results = {"pass": 0, "fail": 0}


def check(cond, msg):
    if cond:
        _results["pass"] += 1
        print("  [ok]  " + msg)
    else:
        _results["fail"] += 1
        print("  [FAIL] " + msg)


def finish(name):
    p, f = _results["pass"], _results["fail"]
    print(f"{name}: {p} passed, {f} failed")
    sys.exit(0 if f == 0 else 1)


# ----------------------------------------------------------------------------
# polynomials over Q
# ----------------------------------------------------------------------------

def ptrim(a):
    a = [Fraction(x) for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a if a else [Fraction(0)]


def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def psub(a, b):
    return padd(a, [-x for x in b])


def pmul(a, b):
    c = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] += x * y
    return ptrim(c)


def pdivmod(a, b):
    a, b = ptrim(a), ptrim(b)
    if len(a) < len(b):
        return [Fraction(0)], a
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    r = a[:]
    lb = b[-1]
    for k in range(len(a) - len(b), -1, -1):
        t = r[k + len(b) - 1] / lb
        q[k] = t
        if t:
            for i, y in enumerate(b):
                r[i + k] -= t * y
    return ptrim(q), ptrim(r[:len(b) - 1] or [0])


def peval(a, x):
    s = 0
    for c in reversed(a):
        s = s * x + c
    return s


def pderiv(a):
    return ptrim([i * a[i] for i in range(1, len(a))] or [0])


def is_zero_poly(a):
    return all(x == 0 for x in a)


def cyclotomic(n):
    """n-th cyclotomic polynomial, by dividing q^n - 1 by Phi_d for d | n, d < n."""
    f = [Fraction(-1)] + [Fraction(0)] * (n - 1) + [Fraction(1)]
    for d in range(1, n):
        if n % d == 0:
            f, r = pdivmod(f, cyclotomic(d))
            assert is_zero_poly(r)
    return f


# ----------------------------------------------------------------------------
# the quotient ring Q[q]/(g)
# ----------------------------------------------------------------------------

class QuotRing:
    def __init__(self, g):
        self.g = ptrim(g)
        assert self.g[-1] == 1, "modulus must be monic"
        self.deg = len(self.g) - 1

    def red(self, a):
        return pdivmod(a, self.g)[1]

    def __call__(self, a):
        if isinstance(a, El):
            return a
        if isinstance(a, (int, Fraction)):
            a = [a]
        return El(self, self.red(ptrim(a)))

    def gen(self):
        return self([0, 1])


class El:
    __slots__ = ("R", "c")

    def __init__(self, R, c):
        self.R, self.c = R, c

    def _co(self, o):
        return o if isinstance(o, El) else self.R(o)

    def __add__(self, o):
        return El(self.R, padd(self.c, self._co(o).c))

    __radd__ = __add__

    def __sub__(self, o):
        return El(self.R, psub(self.c, self._co(o).c))

    def __rsub__(self, o):
        return self._co(o) - self

    def __neg__(self):
        return El(self.R, [-x for x in self.c])

    def __mul__(self, o):
        return El(self.R, self.R.red(pmul(self.c, self._co(o).c)))

    __rmul__ = __mul__

    def __pow__(self, k):
        if k < 0:
            return self.inv() ** (-k)
        r, b = self.R(1), self
        while k:
            if k & 1:
                r = r * b
            b = b * b
            k >>= 1
        return r

    def inv(self):
        """inverse modulo g via the extended Euclidean algorithm (requires gcd = 1)."""
        r0, r1 = self.R.g, self.c
        s0, s1 = [Fraction(0)], [Fraction(1)]   # coefficients of self.c
        while not is_zero_poly(r1):
            qq, rr = pdivmod(r0, r1)
            r0, r1 = r1, rr
            s0, s1 = s1, psub(s0, pmul(qq, s1))
        if len(r0) != 1 or r0[0] == 0:
            raise ZeroDivisionError("element is not a unit in Q[q]/(g)")
        return El(self.R, self.R.red([x / r0[0] for x in s0]))

    def __truediv__(self, o):
        return self * self._co(o).inv()

    def __rtruediv__(self, o):
        return self._co(o) * self.inv()

    def is_zero(self):
        return is_zero_poly(self.c)

    def __eq__(self, o):
        return (self - o).is_zero()

    def __hash__(self):
        return 0


def inv(x):
    if isinstance(x, (int, Fraction)):
        return Fraction(1) / x
    return x.inv()


# ----------------------------------------------------------------------------
# first-order dual numbers
# ----------------------------------------------------------------------------

class Dual:
    """x + y*eps with eps^2 = 0; x, y live in any commutative ring."""
    __slots__ = ("x", "y")

    def __init__(self, x, y=0):
        self.x, self.y = x, y

    @staticmethod
    def _co(o):
        return o if isinstance(o, Dual) else Dual(o, 0)

    def __add__(self, o):
        o = self._co(o)
        return Dual(self.x + o.x, self.y + o.y)

    __radd__ = __add__

    def __sub__(self, o):
        o = self._co(o)
        return Dual(self.x - o.x, self.y - o.y)

    def __rsub__(self, o):
        return self._co(o) - self

    def __neg__(self):
        return Dual(-self.x, -self.y)

    def __mul__(self, o):
        o = self._co(o)
        return Dual(self.x * o.x, self.x * o.y + self.y * o.x)

    __rmul__ = __mul__

    def inv(self):
        ix = inv(self.x)
        return Dual(ix, -self.y * ix * ix)

    def __truediv__(self, o):
        return self * self._co(o).inv()

    def __rtruediv__(self, o):
        return self._co(o) * self.inv()

    def __pow__(self, k):
        if k < 0:
            return self.inv() ** (-k)
        r = Dual(self.x * 0 + 1, self.x * 0)
        for _ in range(k):
            r = r * self
        return r


# ----------------------------------------------------------------------------
# q-Pochhammer symbols and the sums of the paper
# ----------------------------------------------------------------------------

def poch(x, Q, k, one=Fraction(1)):
    """(x; Q)_k = prod_{h=0}^{k-1} (1 - x Q^h)."""
    r = one
    p = x
    for _ in range(k):
        r = r * (one - p)
        p = p * Q
    return r


def poch_list(x, Q, K, one=Fraction(1)):
    """[(x;Q)_0, ..., (x;Q)_K]."""
    out = [one]
    p = x
    for _ in range(K):
        out.append(out[-1] * (one - p))
        p = p * Q
    return out


def F_sum(a, q, c, m, one=Fraction(1)):
    """F_m(a,q,c) = sum_{i,j=0}^m (aq;Q)_{i+j}(q;Q)_i(c,-c;Q)_j Q^{i+j}
                   / ((Q;Q)_i^2 (Q;Q)_j (c^2;Q)_j (-aQ;Q)_j),  Q = q^2.
    With a = 1 this is S_m(q,c)."""
    Q = q * q
    A = poch_list(a * q, Q, 2 * m, one)
    B = poch_list(q, Q, m, one)
    QQ = poch_list(Q, Q, m, one)
    Cp = poch_list(c, Q, m, one)
    Cm = poch_list(-c, Q, m, one)
    C2 = poch_list(c * c, Q, m, one)
    mA = poch_list(-a * Q, Q, m, one)
    Qp = [one]
    for _ in range(2 * m):
        Qp.append(Qp[-1] * Q)
    left = [B[i] * Qp[i] * inv(QQ[i] * QQ[i]) for i in range(m + 1)]
    right = [Cp[j] * Cm[j] * Qp[j] * inv(QQ[j] * C2[j] * mA[j]) for j in range(m + 1)]
    s = one * 0
    for i in range(m + 1):
        for j in range(m + 1):
            s = s + A[i + j] * left[i] * right[j]
    return s


def S_sum(q, c, m, one=Fraction(1)):
    return F_sum(one, q, c, m, one)


def E_val(q, c, m, one=Fraction(1)):
    """E_m(q,c) of (1.6), m = 2r even, n = 2m+1."""
    assert m % 2 == 0
    r, n = m // 2, 2 * m + 1
    Q = q * q
    num = q ** m * poch(q, Q, m, one) * poch(Q, Q * Q, r, one)
    prod = one
    for h in range(r):
        prod = prod * (c * c - q ** (4 - 2 * n + 4 * h))
    den = poch(Q, Q, m, one) * poch(q ** (4 - 2 * n), Q * Q, r, one) * poch(c * c * Q, Q * Q, r, one)
    return num * prod * inv(den)


def L_val(q, c, m, one=Fraction(1)):
    """L_m(q,c) of (1.7)."""
    assert m % 2 == 0
    r = m // 2
    s = one * m
    for h in range(m):
        x = q ** (2 * h + 1)
        s = s + x * inv(one - x)
    for h in range(r):
        x = q ** (4 * h + 4)
        s = s + 2 * (x * inv(one - x) - x * inv(c * c - x))
    return s


# ----------------------------------------------------------------------------
# the prime field F_l (for fast, large-n cross-checks)
# ----------------------------------------------------------------------------

class Fp:
    __slots__ = ("v", "p")

    def __init__(self, v, p):
        self.p = p
        self.v = v % p

    def _co(self, o):
        return o if isinstance(o, Fp) else Fp(int(o), self.p)

    def __add__(self, o):
        return Fp(self.v + self._co(o).v, self.p)

    __radd__ = __add__

    def __sub__(self, o):
        return Fp(self.v - self._co(o).v, self.p)

    def __rsub__(self, o):
        return self._co(o) - self

    def __neg__(self):
        return Fp(-self.v, self.p)

    def __mul__(self, o):
        return Fp(self.v * self._co(o).v, self.p)

    __rmul__ = __mul__

    def inv(self):
        if self.v == 0:
            raise ZeroDivisionError
        return Fp(pow(self.v, self.p - 2, self.p), self.p)

    def __truediv__(self, o):
        return self * self._co(o).inv()

    def __pow__(self, k):
        if k < 0:
            return self.inv() ** (-k)
        return Fp(pow(self.v, k, self.p), self.p)

    def __eq__(self, o):
        return self.v == self._co(o).v

    def __hash__(self):
        return self.v


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def primitive_roots_of_unity(n, p):
    """all elements of exact multiplicative order n in F_p (requires n | p-1)."""
    assert (p - 1) % n == 0
    out = []
    for g in range(2, p):
        z = pow(g, (p - 1) // n, p)
        if all(pow(z, n // d, p) != 1 for d in range(2, n + 1) if n % d == 0 and is_prime(d)):
            if z not in out:
                out.append(z)
        if len(out) == sum(1 for k in range(1, n + 1) if _gcd(k, n) == 1):
            break
    return out


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a
