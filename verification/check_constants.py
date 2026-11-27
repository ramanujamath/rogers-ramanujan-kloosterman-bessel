"""Constants of Proposition 9.1 and of the sign theorem (Theorem 1.4).

Theorem 1.4 argument:
  |first term| > (1/50) n^{-3/4} exp(4 pi sqrt n / 5)        (weights |A|,|A*| >= phi^{-2})
  |remainder|  < 30 exp(2 pi sqrt n / 5)                      (Prop 9.1 with M = 1)
  so the first term decides the sign once exp(2 pi sqrt n/5) > 1500 n^{3/4},
  which holds for all n >= 81; the range n <= 80 is checked exactly.

Rational inequalities are checked exactly; Bessel facts on a grid.

Usage: python3 check_constants.py
"""

import math
from fractions import Fraction as Fr

from scipy.special import ive

from common import PHI, A, A_star, C_coeffs, D_coeffs


def ok(msg):
    print("[ok]", msg)


def main():
    # weights
    vals = {abs(A(n)) for n in range(1, 6)} | {abs(A_star(n)) for n in range(1, 6)}
    assert abs(min(vals) - PHI ** -2) < 1e-12
    ok(f"min over n of |A_n|, |A*_n| = phi^-2 = {PHI ** -2:.5f}; max |beta| = 2 phi")

    # Prop 9.1 constant with M = 1:  (8 pi^2 phi / 25)(zeta(3/2)^2 - 1) < 30
    K = 10 ** 6
    zeta_up = sum(k ** -1.5 for k in range(1, K)) + K ** -1.5 + 2 / math.sqrt(K)
    assert zeta_up < 2.62 and math.pi ** 2 < 9.87 and PHI < 1.6181
    c = 8 * Fr(987, 100) * Fr(16181, 10000) / 25 * (Fr(262, 100) ** 2 - 1)
    assert c < 30
    ok(f"(8 pi^2 phi/25)(zeta(3/2)^2 - 1) < {float(c):.3f} < 30")

    # lower bound for I_1 (as in the level-9/12 papers): I_1(x) > 2 e^x / (9 pi sqrt x), x >= 1
    for k in range(100, 40001):
        x = k / 100
        assert ive(1, x) > 2 / (9 * math.pi * math.sqrt(x))
    ok("I_1(x) > 2 e^x/(9 pi sqrt x) on [1, 400]")

    # first term: (2 pi w /(5 sqrt n)) I_1(x), x = 4 pi sqrt n/5, sqrt x = 2 sqrt(pi/5) n^{1/4}
    #   > 2 w / (45 sqrt(pi/5)) n^{-3/4} e^x  >= (1/50) n^{-3/4} e^x  for w >= phi^{-2}
    lhs = 2 * PHI ** -2 / (45 * math.sqrt(math.pi / 5))
    assert lhs > 1 / 50
    # exact form: 100 phi^{-2} > 45 sqrt(pi/5)  <=  100*0.3819 > 45*0.7928  and phi^-2 > 0.3819
    assert PHI ** -2 > 0.3819 and math.sqrt(math.pi / 5) < 0.7928 and 100 * Fr(3819, 10000) > 45 * Fr(7928, 10000)
    ok(f"first term > (1/50) n^(-3/4) e^(4 pi sqrt n/5)  [constant {lhs:.5f}]")

    # threshold n >= 81:  exp(2 pi sqrt n/5) > 1500 n^{3/4}
    assert 18 * Fr(31, 10) / 5 > 11                       # 18 pi/5 > 11 since pi > 3.1
    assert Fr(2718, 1000) ** 11 > 1500 * 27                # e^11 > 1500 * 81^{3/4}
    assert all(math.pi / (5 * math.sqrt(n)) - 3 / (4 * n) > 0 for n in range(2, 100000))
    ok(f"e^(18 pi/5) > e^11 > {float(Fr(2718, 1000) ** 11):.0f} > 40500 = 1500 * 81^(3/4); "
       "ratio increasing for n >= 2")
    first = next(n for n in range(1, 1000)
                 if all(math.exp(2 * math.pi * math.sqrt(m) / 5) > 1500 * m ** 0.75
                        for m in range(n, n + 500)))
    ok(f"(9.4) in fact holds from n = {first}; the manuscript uses n >= 81")

    # finite range n <= 80: signs of C, D agree with A_n, A*_n
    C, D = C_coeffs(80), D_coeffs(80)
    for n in range(1, 81):
        assert C[n] != 0 and (C[n] > 0) == (A(n) > 0), n
        assert D[n] != 0 and (D[n] > 0) == (A_star(n) > 0), n
    ok("for 1 <= n <= 80, sgn C(n) = sgn A_n and sgn D(n) = sgn A*_n (exact)")


if __name__ == "__main__":
    main()
