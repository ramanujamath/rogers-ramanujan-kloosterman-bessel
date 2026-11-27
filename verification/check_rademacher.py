"""Numerical checks of the exact formulas (Theorem 1.1), the tail bound
(Proposition 9.1) and the asymptotics (Corollary 1.3, eq. (9.2)).

Part A (double precision, numpy):
  truncate (1.6) and (1.7) at m <= MMAX and compare with the exact C(n), D(n)
  for 1 <= n <= NMAX; reproduce the table of Section 10.

Part B (80-digit decimal arithmetic):
  for 1 <= n <= NB and M in {1, 2}, the true remainders
      E_M(n) = C(n) - sum_{m <= M} (term m),   and the same for D(n),
  satisfy the bound of Proposition 9.1.  Also checks the asymptotic
  formula (1.9) for C and D and the two-term formula (9.2) numerically.

Usage: python3 check_rademacher.py [NMAX] [MMAX] [NB]
"""

import math
import sys
from decimal import Decimal, getcontext
from math import gcd

import numpy as np
from scipy.special import iv

from common import PHI, A, A_star, B, B_star, C_coeffs, D_coeffs, tau

ZETA32 = Decimal("2.6123753486854883433485675679")   # zeta(3/2)


# ---------------------------------------------------------------- Part A
def truncated(NMAX, MMAX):
    ns = np.arange(1, NMAX + 1)
    sq = np.sqrt(ns.astype(float))
    totC = np.zeros(NMAX)
    totD = np.zeros(NMAX)
    a_n = np.array([A(n) for n in ns]); b_n = np.array([B(n) for n in ns])
    as_n = np.array([A_star(n) for n in ns]); bs_n = np.array([B_star(n) for n in ns])
    for m in range(1, MMAX + 1):
        if m % 5 == 0:
            continue
        if m == 1:
            S = np.ones(NMAX)
        else:
            x = np.array([u for u in range(m) if gcd(u, m) == 1])
            xbar = np.array([pow(int(u), -1, m) for u in x])
            i25 = pow(25, -1, m)
            phase = ((-np.outer(ns, x) * i25) % m + xbar[None, :]) % m
            S = np.cos(2 * np.pi * phase / m).sum(axis=1)   # S is real (x -> -x)
        bes = iv(1, 4 * np.pi * sq / (5 * m)) / m
        if m % 5 in (1, 4):
            totC += a_n * S * bes
            totD += as_n * S * bes
        else:
            totC += b_n * S * bes
            totD += bs_n * S * bes
    pref = 2 * np.pi / (5 * sq)
    return pref * totC, pref * totD


def part_a(NMAX=100, MMAX=2000):
    C, D = C_coeffs(NMAX), D_coeffs(NMAX)
    tc, td = truncated(NMAX, MMAX)
    errC = max(abs(tc[n - 1] - C[n]) for n in range(1, NMAX + 1))
    errD = max(abs(td[n - 1] - D[n]) for n in range(1, NMAX + 1))
    for n in range(1, NMAX + 1):
        assert round(tc[n - 1]) == C[n], ("C", n, tc[n - 1], C[n])
        assert round(td[n - 1]) == D[n], ("D", n, td[n - 1], D[n])
    print(f"[ok] (1.6), (1.7) truncated at m <= {MMAX} round to C(n), D(n) for "
          f"1 <= n <= {NMAX} (max errors {errC:.4f}, {errD:.4f})")
    print("     n   C(n)   sum(m<=%d)      D(n)   sum(m<=%d)" % (MMAX, MMAX))
    for n in (1, 2, 5, 10, 20):
        print(f"    {n:2d} {C[n]:6d} {tc[n-1]:14.10f} {D[n]:6d} {td[n-1]:14.10f}")


# ---------------------------------------------------------------- Part B
def dec_pi():
    def arctan_inv(x):
        x = Decimal(x)
        s, term, k, x2 = Decimal(0), 1 / x, 1, x * x
        while term != 0:
            s += term / k if (k // 2) % 2 == 0 else -term / k
            term /= x2
            k += 2
        return s
    return 4 * (4 * arctan_inv(5) - arctan_inv(239))


def dec_I1(x):
    half = x / 2
    term = s = half
    j = 0
    while True:
        j += 1
        term = term * half * half / (j * (j + 1))
        s += term
        if term < s * Decimal(10) ** (-getcontext().prec):
            return s


def part_b(NB=3000):
    getcontext().prec = 80
    PI = dec_pi()
    phi = (1 + Decimal(5).sqrt()) / 2
    # exact values of the weights, period 5 in n
    Av = {0: -1, 1: -1, 2: phi ** 2, 3: -2 * phi, 4: phi ** 2}
    Asv = {0: -1, 1: phi ** -2, 2: 2 / phi, 3: phi ** -2, 4: -1}
    Bv = {k: Decimal(repr(B(k if k else 5))) for k in range(5)}      # only enter at m = 2
    Bsv = {k: Decimal(repr(B_star(k if k else 5))) for k in range(5)}
    for k in range(5):
        assert abs(float(Av[k]) - A(k + 5)) < 1e-12 and abs(float(Asv[k]) - A_star(k + 5)) < 1e-12
    C, D = C_coeffs(NB), D_coeffs(NB)
    const = 8 * PI ** 2 * phi / 25
    tail1 = ZETA32 ** 2 - 1
    tail2 = tail1 - Decimal(2) / Decimal(2).sqrt() ** 3
    worst = {1: 0.0, 2: 0.0}
    for n in range(1, NB + 1):
        sn = Decimal(n).sqrt()
        k = n % 5
        I_main = dec_I1(4 * PI * sn / 5)
        I_two = dec_I1(2 * PI * sn / 5)
        sgn = 1 if n % 2 == 1 else -1                     # (-1)^{n+1}
        for coeff, w1, w2 in ((C[n], Av[k], Bv[k]), (D[n], Asv[k], Bsv[k])):
            t1 = 2 * PI * w1 / (5 * sn) * I_main
            t2 = PI * w2 / (5 * sn) * sgn * I_two
            E1 = abs(Decimal(coeff) - t1)
            E2 = abs(Decimal(coeff) - t1 - t2)
            b1 = const * (4 * PI * sn / 10).exp() * tail1
            b2 = const * (4 * PI * sn / 15).exp() * tail2
            assert E1 <= b1 and E2 <= b2, n
            worst[1] = max(worst[1], float(E1 / b1))
            worst[2] = max(worst[2], float(E2 / b2))
    print(f"[ok] Proposition 9.1 holds for M = 1, 2 and 1 <= n <= {NB}, for both C and D "
          f"(largest |E_M|/bound: {worst[1]:.3f}, {worst[2]:.3f})")
    print("[ok] (9.2): C(n), D(n) minus the m = 1, 2 terms is O(exp(4 pi sqrt n / 15))")

    for n in (1000, 2001, 2999):
        x = 4 * math.pi * math.sqrt(n) / 5
        br = 1 - 15 / (32 * math.pi * math.sqrt(n)) - 375 / (2048 * math.pi ** 2 * n)
        lc = A(n) / math.sqrt(10) * n ** -0.75 * math.exp(x) * br
        ld = A_star(n) / math.sqrt(10) * n ** -0.75 * math.exp(x) * br
        rc, rd = abs(C[n] / lc - 1), abs(D[n] / ld - 1)
        assert rc < 10 * n ** -1.5 and rd < 10 * n ** -1.5
        print(f"     n = {n}: C/asymp - 1 = {rc:.1e},  D/asymp - 1 = {rd:.1e}  "
              f"(n^-3/2 = {n ** -1.5:.1e})")
    print("[ok] asymptotic formula (1.9) for C(n) and D(n)")


if __name__ == "__main__":
    a = [int(x) for x in sys.argv[1:]]
    part_a(a[0] if len(a) > 0 else 100, a[1] if len(a) > 1 else 2000)
    part_b(a[2] if len(a) > 2 else 3000)
