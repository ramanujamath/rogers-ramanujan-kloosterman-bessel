"""Checks of the double-coset tables, the restricted Kloosterman sums and their
reduction to classical Kloosterman sums (Sections 6-8).

  (a) Double-coset tables (Section 6 for F, Section 8 for G): for each polar
      cusp matrix gamma_p and every g in H with small entries,
      gamma_p^{-1} g has lower row (c, d) with c > 0 in exactly the listed
      classes (c mod 25, d mod 5); conversely every listed class with
      gcd(c, d) = 1 is realised.
  (b) Lemma 7.1:  K_r(n; 5m) = zeta^{mbar (n r - r^{-1})} S(-n * inv(25), 1; m).
  (c) For c = 5m, the four-cusp combination of Prop 6.2 (eqs. (6.3), (8.4)) equals
      beta_n(m) S(-n inv(25), 1; m)    (this is what turns (6.3) into (1.6)),
      and the analogous combination for G equals beta*_n(m) S(...).
  (d) A_{5n} = B_{5n} = A*_{5n} = B*_{5n} = -1   (Corollary 1.2).
  (e) Weil bound |S(a, 1; m)| <= tau(m) sqrt(m) and |beta|, |beta*| <= 2 phi.
  (f) S(-n, 1; 2) = (-1)^{n+1}   (eq. (9.2)).

Usage: python3 check_kloosterman.py [MMAX]
"""

import cmath
import math
import sys
from math import gcd

from common import (PHI, ZETA, A, A_star, B, B_star, beta, beta_star, in_H,
                    kloosterman, tau, units)

TOL = 1e-8

TABLE_F = {(2, 1, 5, 3): {(5, 3), (20, 2)}, (3, 1, 5, 2): {(5, 2), (20, 3)},
           (3, 2, 10, 7): {(10, 2), (15, 3)}, (7, 2, 10, 3): {(10, 3), (15, 2)}}
TABLE_G = {(1, 0, 5, 1): {(5, 4), (20, 1)}, (4, 3, 5, 4): {(5, 1), (20, 4)},
           (1, 0, 10, 1): {(10, 4), (15, 1)}, (9, 8, 10, 9): {(10, 1), (15, 4)}}


def inv_mat(g):
    a, b, c, d = g
    return (d, -b, -c, a)


def mul(g, h):
    a, b, c, d = g
    e, f, gg, hh = h
    return (a * e + b * gg, a * f + b * hh, c * e + d * gg, c * f + d * hh)


def check_tables():
    for table in (TABLE_F, TABLE_G):
        for gp, classes in table.items():
            seen = set()
            for c in range(25, 251, 25):
                for cc in (c, -c):
                    for a in range(-40, 41):
                        for d in range(-40, 41):
                            if (a * d - 1) % cc:
                                continue
                            g = (a, (a * d - 1) // cc, cc, d)
                            if not in_H(g):
                                continue
                            h = mul(inv_mat(gp), g)
                            if h[2] < 0:
                                h = tuple(-x for x in h)
                            if h[2] > 0:
                                cls = (h[2] % 25, h[3] % 5)
                                assert cls in classes, (gp, g, h)
                                seen.add(cls)
            assert seen == classes, (gp, seen)
            # converse: every listed class is realised by some element of H
            for (c25, d5) in classes:
                for c in range(c25, 400, 25):
                    for d in range(d5, c, 5):
                        if gcd(c, d) != 1:
                            continue
                        a = pow(d, -1, c)
                        ok = False
                        for k in range(10):
                            aa = a + k * c
                            h = (aa, (aa * d - 1) // c, c, d)
                            if in_H(mul(gp, h)):
                                ok = True
                                break
                        assert ok, (gp, c, d)
    print("[ok] (a) double-coset tables of Sections 6 and 8 (both directions)")


def K(r, n, c):
    return sum(cmath.exp(2j * math.pi * ((n * d - pow(d, -1, c)) % c) / c)
               for d in units(c) if d % 5 == r)


def main(MMAX=60):
    check_tables()
    z = ZETA
    worst = 0.0
    for m in range(1, MMAX + 1):
        if m % 5 == 0:
            continue
        c = 5 * m
        mbar = pow(m, -1, 5)
        for n in range(1, c + 1):
            S = kloosterman((-n * pow(25, -1, m)) % m if m > 1 else 0, 1, m)
            for r in (1, 2, 3, 4):
                lhs = K(r, n, c)
                rhs = z ** ((mbar * (n * r - pow(r, -1, 5))) % 5) * S
                assert abs(lhs - rhs) < TOL, ("Lemma 7.1", r, n, m)
            K1, K2, K3, K4 = (K(r, n, c) for r in (1, 2, 3, 4))
            cls = c % 25
            if cls == 5:
                f, g = -PHI * (z**3 * K3 + z**2 * K2), (z * K4 + z**4 * K1) / PHI
            elif cls == 20:
                f, g = -PHI * (z**3 * K2 + z**2 * K3), (z * K1 + z**4 * K4) / PHI
            elif cls == 10:
                f, g = (z * K2 + z**4 * K3) / PHI, -PHI * (z**3 * K4 + z**2 * K1)
            else:
                f, g = (z * K3 + z**4 * K2) / PHI, -PHI * (z**3 * K1 + z**2 * K4)
            assert abs(f - beta(n, m) * S) < 1e-7, ("F weights", n, m)
            assert abs(g - beta_star(n, m) * S) < 1e-7, ("G weights", n, m)
            worst = max(worst, abs(S) / (tau(m) * math.sqrt(m)))
    print(f"[ok] (b) Lemma 7.1 and (c) four-cusp weights -> beta_n(m), beta*_n(m), "
          f"for all 5 !| m <= {MMAX} and all n mod 5m")
    for n in range(1, 200):
        if n % 5 == 0:
            assert all(abs(x + 1) < 1e-12 for x in (A(n), B(n), A_star(n), B_star(n)))
        assert max(abs(A(n)), abs(B(n)), abs(A_star(n)), abs(B_star(n))) <= 2 * PHI + 1e-12
        assert abs(kloosterman(-n % 2, 1, 2) - (-1) ** (n + 1)) < TOL
    print("[ok] (d) A,B,A*,B* all equal -1 at n = 0 mod 5;  |beta|, |beta*| <= 2 phi")
    print(f"[ok] (e) Weil bound: max |S|/(tau(m) sqrt m) = {worst:.4f} <= 1;  "
          "(f) S(-n,1;2) = (-1)^(n+1)")
    assert worst <= 1 + TOL


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 60)
