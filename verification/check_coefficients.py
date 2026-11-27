"""Exact checks on C(n), D(n) and the algebraic identity behind D(5n) = C(5n).

1. Recurrences (Prop 2.1) agree with direct expansion of the products.
2. First 30 values of C agree with OEIS A285630; the table of D in Section 2.
3. D(5n) = C(5n) for all 5n <= N.
4. Known sign patterns (Baruah-Sarma; He-Zhang) hold for 1 <= n <= N:
       C: (5n, 5n+1, 5n+2, 5n+3, 5n+4) signs (-, -, +, -, +), n >= 0, except C(0) = 1
       D: (-, +, +, +, -), except D(0) = 1
   These are not proved in the paper (they are cited), but they agree with the
   leading terms A_n, A*_n of the exact formulas.
5. Polynomial identities of Section 8:
       N(v) E(v) (v^2 + v - 1) = v^10 + 11 v^5 - 1,
       (N^2 - E^2)(v^2 + v - 1) = 10v - 5v^2 + 35v^3 - 55v^4 - 55v^6 - 35v^7 - 5v^8 - 10v^9,
   and, as power series in q with v = R(q^5) = q prod(...), F = N(v)/E(v).

Exact integer arithmetic throughout.

Usage: python3 check_coefficients.py [N]
"""

import sys

from common import C_coeffs, D_coeffs, coeffs_by_product

OEIS = [1, -5, 15, -30, 40, -25, -35, 140, -250, 285, -150, -210, 740, -1230, 1330,
        -675, -880, 3015, -4830, 5025, -2450, -3135, 10380, -16180, 16450, -7875,
        -9785, 31850, -48720, 48600]
D_TABLE = [1, 5, 10, 5, -15, -25, 10, 60, 25, -110, -150]


# --- tiny exact polynomial / power-series helpers (lists of ints, low degree first)
def pmul(a, b, N=None):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out if N is None else (out + [0] * (N + 1))[:N + 1]


def psub(a, b):
    n = max(len(a), len(b))
    a, b = a + [0] * (n - len(a)), b + [0] * (n - len(b))
    return [x - y for x, y in zip(a, b)]


def strip(a):
    while a and a[-1] == 0:
        a = a[:-1]
    return a


def series_inverse(a, N):
    assert a[0] in (1, -1)
    inv = [0] * (N + 1)
    inv[0] = a[0]
    for n in range(1, N + 1):
        s = sum(a[k] * inv[n - k] for k in range(1, min(n, len(a) - 1) + 1))
        inv[n] = -s * a[0]
    return inv


def compose(poly, v, N):
    """poly(v(q)) truncated at q^N, poly in v given low-first."""
    out = [0] * (N + 1)
    power = [1] + [0] * N
    for coef in poly:
        if coef:
            out = [o + coef * p for o, p in zip(out, power)]
        power = pmul(power, v, N)
    return out


def v_series(N):
    """v = R(q^5) = q * prod_k (1-q^{25k+5})(1-q^{25k+20}) / ((1-q^{25k+10})(1-q^{25k+15}))."""
    c = [0] * (N + 1)
    c[0] = 1
    for r in range(1, N + 1):
        ex = {5: 1, 20: 1, 10: -1, 15: -1}.get(r % 25, 0)
        if ex == 1:
            for i in range(N, r - 1, -1):
                c[i] -= c[i - r]
        elif ex == -1:
            for i in range(r, N + 1):
                c[i] += c[i - r]
    return [0] + c[:N]


def main(N=5000):
    M = 1500
    assert C_coeffs(M) == coeffs_by_product(M, 1)
    assert D_coeffs(M) == coeffs_by_product(M, -1)
    print(f"[ok] recurrences (2.1) agree with direct product expansion up to q^{M}")

    C, D = C_coeffs(N), D_coeffs(N)
    assert C[:30] == OEIS and D[:11] == D_TABLE
    print("[ok] C(0..29) match OEIS A285630; D(0..10) match the table in Section 2")

    assert all(C[k] == D[k] for k in range(0, N + 1, 5))
    print(f"[ok] D(5n) = C(5n) for 5n <= {N}")

    patC, patD = (-1, -1, 1, -1, 1), (-1, 1, 1, 1, -1)
    for n in range(1, N + 1):
        assert (C[n] > 0) - (C[n] < 0) == patC[n % 5], ("C", n)
        assert (D[n] > 0) - (D[n] < 0) == patD[n % 5], ("D", n)
    print(f"[ok] sign patterns C: (-,-,+,-,+), D: (-,+,+,+,-) hold for 1 <= n <= {N}")

    Np = [1, -2, 4, -3, 1]           # v^4 - 3v^3 + 4v^2 - 2v + 1  (low first)
    Ep = [1, 3, 4, 2, 1]             # v^4 + 2v^3 + 4v^2 + 3v + 1
    w = [-1, 1, 1]                   # v^2 + v - 1
    assert strip(pmul(pmul(Np, Ep), w)) == [-1, 0, 0, 0, 0, 11, 0, 0, 0, 0, 1]
    num = strip(pmul(psub(pmul(Np, Np), pmul(Ep, Ep)), w))
    assert num == [0, 10, -5, 35, -55, 0, -55, -35, -5, -10], num
    print("[ok] N E (v^2+v-1) = v^10 + 11v^5 - 1 and (N^2-E^2)(v^2+v-1) as stated")

    L = 600
    v = v_series(L)
    Fs = pmul(compose(Np, v, L), series_inverse(compose(Ep, v, L), L), L)
    assert Fs == C_coeffs(L)
    print(f"[ok] F = N(v)/E(v) with v = R(q^5), as power series to q^{L}")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 5000)
