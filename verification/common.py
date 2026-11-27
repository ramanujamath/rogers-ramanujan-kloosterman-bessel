"""Shared helpers.

Notation follows the manuscript:

    R(q)  = q^{1/5} (q, q^4; q^5)_inf / (q^2, q^3; q^5)_inf      (Rogers-Ramanujan)
    F     = R(q)^5 / R(q^5) = sum C(n) q^n  = prod_{r>=1} (1 - q^r)^{e_r}
    G     = 1/F             = sum D(n) q^n  = prod_{r>=1} (1 - q^r)^{-e_r}

    e_r = 5 (1[r = +-1 mod 5] - 1[r = +-2 mod 5]) + 1[r = 10,15 mod 25] - 1[r = 5,20 mod 25]

Coefficient routines use exact integer arithmetic.
"""

import cmath
import math
from math import gcd

PHI = (1 + 5 ** 0.5) / 2
ZETA = cmath.exp(2j * math.pi / 5)


def e_r(r):
    v = 0
    if r % 5 in (1, 4):
        v += 5
    elif r % 5 in (2, 3):
        v -= 5
    if r % 25 in (10, 15):
        v += 1
    elif r % 25 in (5, 20):
        v -= 1
    return v


def s_k(N):
    """s(k) = sum_{r | k} r e_r, k = 0..N (s[0] unused)."""
    s = [0] * (N + 1)
    for r in range(1, N + 1):
        w = r * e_r(r)
        if w:
            for k in range(r, N + 1, r):
                s[k] += w
    return s


def coeffs_by_recurrence(N, sign):
    """sign = -1: C(n) via n C(n) = -sum s(k) C(n-k); sign = +1: D(n)."""
    s = s_k(N)
    c = [0] * (N + 1)
    c[0] = 1
    for n in range(1, N + 1):
        t = sum(s[k] * c[n - k] for k in range(1, n + 1)) * sign
        if t % n:
            raise AssertionError(f"non-exact division at n={n}")
        c[n] = t // n
    return c


def C_coeffs(N):
    return coeffs_by_recurrence(N, -1)


def D_coeffs(N):
    return coeffs_by_recurrence(N, +1)


def coeffs_by_product(N, sign):
    """Coefficients of prod (1-q^r)^{sign * e_r} by direct multiplication."""
    c = [0] * (N + 1)
    c[0] = 1
    for r in range(1, N + 1):
        ex = sign * e_r(r)
        for _ in range(abs(ex)):
            if ex > 0:
                for i in range(N, r - 1, -1):
                    c[i] -= c[i - r]
            else:
                for i in range(r, N + 1):
                    c[i] += c[i - r]
    return c


def A(n):
    return -2 * PHI * math.cos(2 * math.pi * (3 * n + 1) / 5)


def B(n):
    return 2 / PHI * math.cos(2 * math.pi * (n + 2) / 5)


def A_star(n):
    return 2 / PHI * math.cos(2 * math.pi * (n + 3) / 5)


def B_star(n):
    return -2 * PHI * math.cos(2 * math.pi * (2 * n + 1) / 5)


def beta(n, m):
    return A(n) if m % 5 in (1, 4) else B(n)


def beta_star(n, m):
    return A_star(n) if m % 5 in (1, 4) else B_star(n)


def units(c):
    return [d for d in range(c) if gcd(d, c) == 1]


def kloosterman(a, b, m):
    """Classical S(a, b; m), with S(a, b; 1) = 1."""
    if m == 1:
        return 1.0
    return sum(cmath.exp(2j * math.pi * ((a * x + b * pow(x, -1, m)) % m) / m)
               for x in units(m))


def tau(n):
    t, m, p = 1, n, 2
    while p * p <= m:
        e = 0
        while m % p == 0:
            m //= p
            e += 1
        t *= e + 1
        p += 1
    if m > 1:
        t *= 2
    return t


# ---------------------------------------------------------- numerical R(tau)
def R(tau, tol=1e-17):
    """Rogers-Ramanujan continued fraction R(tau) via its product (Im tau > 0)."""
    q = cmath.exp(2j * math.pi * tau)
    val = cmath.exp(2j * math.pi * tau / 5)
    k = 0
    while True:
        b = 5 * k
        val *= (1 - q ** (b + 1)) * (1 - q ** (b + 4)) / ((1 - q ** (b + 2)) * (1 - q ** (b + 3)))
        if abs(q ** (b + 1)) < tol:
            return val
        k += 1


def F(tau):
    return R(tau) ** 5 / R(5 * tau)


def act(g, z):
    a, b, c, d = g
    return (a * z + b) / (c * z + d)


def in_H(g):
    a, b, c, d = g
    return (a * d - b * c == 1 and c % 25 == 0
            and ((a % 5 == 1 and d % 5 == 1) or (a % 5 == 4 and d % 5 == 4)))
