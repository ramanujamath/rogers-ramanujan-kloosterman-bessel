"""Numerical checks of the modular facts in Sections 3-4 and 8.

  (a) Duke's laws:  R(z+1) = zeta R(z),  R(-1/z) = (1 - phi R(z)) / (phi + R(z)).
  (b) F is invariant under sample elements of H (c = 0 mod 25, a = d = +-1 mod 5)
      and not invariant under other elements of Gamma_0(25).
  (c) J H J^{-1} = +-Gamma(5) for J = diag(5, 1), checked on all matrices with
      small entries.
  (d) Lemma 4.1:  R(gamma_p z) = -zeta^k / R(z)  for the four matrices gamma_p.
  (e) Lemma 4.2 and (8.2):  limits of R(5 gamma_p z), R(5 delta_p z) as Im z -> oo.
  (f) Principal parts:  F(gamma_p z) Q -> alpha^F_p and G(delta_p z) Q -> alpha^G_p.
  (h) The matrix identities used in the proofs of Lemmas 4.1, 4.2 and Section 8.
  (g) Cusp behaviour of F: simple poles exactly at 2/5, 3/5, 3/10, 7/10;
      simple zeros at 1/5, 4/5, 1/10, 9/10; bounded and nonzero at other cusps.

Usage: python3 check_transformations.py
"""

import cmath
import math

from common import PHI, ZETA, F, R, act, in_H

TOL = 1e-9
PTS = [0.13 + 0.8j, -0.31 + 1.1j, 0.42 + 0.65j]

GAMMA = {"2/5": (2, 1, 5, 3), "3/5": (3, 1, 5, 2), "3/10": (3, 2, 10, 7), "7/10": (7, 2, 10, 3)}
LEMMA41 = {"2/5": 2, "3/5": 3, "3/10": 1, "7/10": 4}
LIM_F = {"2/5": ZETA ** 2 / PHI, "3/5": ZETA ** 3 / PHI, "3/10": -PHI * ZETA ** 4, "7/10": -PHI * ZETA}
ALPHA_F = {"2/5": -PHI * ZETA ** 3, "3/5": -PHI * ZETA ** 2, "3/10": ZETA / PHI, "7/10": ZETA ** 4 / PHI}

DELTA = {"1/5": (1, 0, 5, 1), "4/5": (4, 3, 5, 4), "1/10": (1, 0, 10, 1), "9/10": (9, 8, 10, 9)}
LIM_G = {"1/5": ZETA / PHI, "4/5": ZETA ** 4 / PHI, "1/10": -PHI * ZETA ** 3, "9/10": -PHI * ZETA ** 2}
ALPHA_G = {"1/5": ZETA / PHI, "4/5": ZETA ** 4 / PHI, "1/10": -PHI * ZETA ** 3, "9/10": -PHI * ZETA ** 2}


def close(a, b, tol=TOL):
    return abs(a - b) < tol * max(1, abs(b))


def main():
    for z in PTS:
        assert close(R(z + 1), ZETA * R(z))
        assert close(R(-1 / z), (1 - PHI * R(z)) / (PHI + R(z)))
    print("[ok] (a) Duke's transformation laws (3.3)")

    good = [(1, 1, 0, 1), (1, 0, 25, 1), (-1, 0, 25, -1), (6, 5, 25, 21), (4, 1, 75, 19), (1, 1, 25, 26)]
    bad = [(2, 1, 25, 13), (3, 1, 50, 17)]
    assert all(in_H(g) for g in good)
    assert all(g[0] * g[3] - g[1] * g[2] == 1 and not in_H(g) for g in bad)
    for g in good:
        for z in PTS:
            assert close(F(act(g, z)), F(z), 1e-7), g
    for g in bad:
        assert not close(F(act(g, PTS[0])), F(PTS[0]), 1e-3), g
    print(f"[ok] (b) F invariant under {len(good)} elements of H, not under {len(bad)} others of Gamma_0(25)")

    count = 0
    for a in range(-12, 13):
        for d in range(-12, 13):
            for c in range(-75, 76, 25):
                if c == 0:
                    continue
                if (a * d - 1) % c:
                    continue
                b = (a * d - 1) // c
                g = (a, b, c, d)
                if in_H(g):
                    conj = (a, 5 * b, c // 5, d)        # J g J^{-1}
                    assert all((x - y) % 5 == 0 for x, y in zip(conj, (1, 0, 0, 1))) or \
                        all((x + y) % 5 == 0 for x, y in zip(conj, (1, 0, 0, 1)))
                    count += 1
    back = 0
    for a in range(-24, 25):
        for d in range(-24, 25):
            if not ((a % 5 == 1 and d % 5 == 1) or (a % 5 == 4 and d % 5 == 4)):
                continue
            for c in range(-30, 31, 5):
                if c == 0 or (a * d - 1) % c:
                    continue
                b = (a * d - 1) // c
                if b % 5:
                    continue
                # (a b; c d) in +-Gamma(5); J^{-1} g J = (a, b/5; 5c, d) must lie in H
                assert in_H((a, b // 5, 5 * c, d))
                back += 1
    assert count > 0 and back > 0
    print(f"[ok] (c) J H J^-1 = +-Gamma(5) on small test matrices "
          f"({count} elements of H, {back} of +-Gamma(5))")

    for p, g in GAMMA.items():
        for z in PTS:
            assert close(R(act(g, z)), -ZETA ** LEMMA41[p] / R(z), 1e-8), p
    print("[ok] (d) Lemma 4.1 for the four matrices gamma_p")

    for z0 in (0.17 + 2.5j, -0.4 + 3.0j):
        Q = cmath.exp(2j * math.pi * z0)
        for p, g in GAMMA.items():
            assert abs(R(5 * act(g, z0)) - LIM_F[p]) < 1e-4, p
            assert abs(F(act(g, z0)) * Q - ALPHA_F[p]) < 1e-4, p
        for p, g in DELTA.items():
            assert abs(R(5 * act(g, z0)) - LIM_G[p]) < 1e-4, p
            assert abs(Q / F(act(g, z0)) - ALPHA_G[p]) < 1e-4, p
    print("[ok] (e),(f) cusp limits (4.2), (8.2) and principal parts alpha^F (4.3), alpha^G (8.3)")

    def growth(g):
        vals = [abs(F(act(g, 1j * y))) for y in (1.0, 2.0)]
        return math.log(vals[1] / vals[0]) / (2 * math.pi)  # ~ +1 pole, -1 zero, 0 regular
    from math import gcd
    seen = {"pole": [], "zero": [], "regular": []}
    for c in (1, 2, 3, 5, 10, 25):
        for a in range(c if c > 1 else 1):
            if gcd(a, c) != 1:
                continue
            d = next(d for d in range(1, 30 * c + 1) if (a * d - 1) % c == 0)
            g = (a, (a * d - 1) // c, c, d)
            k = growth(g)
            kind = "pole" if k > 0.9 else ("zero" if k < -0.9 else "regular")
            assert kind == "regular" or abs(abs(k) - 1) < 0.01, (g, k)
            seen[kind].append(f"{a}/{c}")
    assert sorted(seen["pole"]) == sorted(["2/5", "3/5", "3/10", "7/10"]), seen
    assert sorted(seen["zero"]) == sorted(["1/5", "4/5", "1/10", "9/10"]), seen
    print(f"[ok] (g) simple poles at {seen['pole']}, simple zeros at {seen['zero']}, "
          f"regular at the other tested cusps {seen['regular']}")
    check_matrices()


def check_matrices():
    def mul(*ms):
        r = (1, 0, 0, 1)
        for m in ms:
            a, b, c, d = r
            e, f, g, h = m
            r = (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)
        return r
    S, T, Ti = (0, -1, 1, 0), (1, 1, 0, 1), (1, -1, 0, 1)
    Tp = lambda k: mul(*([T] * k)) if k >= 0 else mul(*([Ti] * (-k)))
    neg = lambda m: tuple(-x for x in m)
    m5 = lambda m: tuple(x % 5 for x in m)
    g = (2, 1, 5, 3)
    assert mul(S, Tp(-2), S, T, S, Tp(-1), S) == g
    assert m5((3, 1, 5, 2)) == m5(neg(mul(T, g)))
    assert m5((3, 2, 10, 7)) == m5(neg(mul(Tp(4), g)))
    assert m5((7, 2, 10, 3)) == m5(mul(Tp(2), g))
    assert mul(Tp(2), S, Tp(2), S, T) == (3, 1, 2, 1)
    assert mul(Tp(4), S, Tp(2), S, T) == (7, 3, 2, 1)
    assert neg(mul(S, Tp(-2), S)) == (1, 0, 2, 1)
    assert mul(Tp(4), (1, 0, 2, 1)) == (9, 4, 2, 1)
    assert m5((4, 3, 5, 4)) == m5(neg(Tp(2))) == m5((9, 8, 10, 9))
    assert m5((1, 0, 5, 1)) == m5((1, 0, 10, 1)) == (1, 0, 0, 1)
    print("[ok] (h) matrix decompositions and congruences used in Lemmas 4.1, 4.2 and Section 8")


if __name__ == "__main__":
    main()
