#!/usr/bin/env python3
"""Validation step 7 (run only after the eight-queen result exists): compare result_q8.json with
reference/q8_terms.txt (a_8(1..21)) and with Chaiken–Hanusa–Zaslavsky Part V, Corollary 5.1.

u_8(n) = sum_i gamma_i n^(16-i). A term of degree j in n can only come from a pole of multiplicity > j, so
gamma_0..gamma_4 (degrees 16..12) come from the poles at x = 1 and x = -1 only, and so does gamma_5 (degree 11).
We expand P/D at x = 1 and x = -1 exactly (Laurent principal parts) and read off the n-polynomial coefficients.
"""
import json
import sys
from fractions import Fraction
from math import comb, factorial


def poly_at_shift(p, s):
    """coefficients of p(s - y) as a polynomial in y (p low->high). For x = s - y."""
    out = [Fraction(0)] * len(p)
    for i, c in enumerate(p):
        if c == 0:
            continue
        # (s - y)^i = sum_k C(i,k) s^(i-k) (-y)^k
        for k in range(i + 1):
            out[k] += c * comb(i, k) * Fraction(s) ** (i - k) * (-1) ** k
    return out


def series_div(a, b, n):
    """first n coefficients of a/b, b[0] != 0."""
    q = []
    a = a[:] + [Fraction(0)] * max(0, n - len(a))
    for i in range(n):
        c = a[i] / b[0]
        q.append(c)
        for j in range(1, min(len(b), n - i)):
            a[i + j] -= c * b[j]
    return q


def principal_part(P, D, s):
    """at x = s (s = +-1): A(x) = sum_{k=1}^{e} c_k / (1 - x/s)^k + (regular). Returns [c_1..c_e]."""
    # with x = s(1 - y): 1 - x/s = y
    Py = poly_at_shift([Fraction(c) * Fraction(s) ** i for i, c in enumerate(P)], 1)
    Dy = poly_at_shift([Fraction(c) * Fraction(s) ** i for i, c in enumerate(D)], 1)
    e = 0
    while e < len(Dy) and Dy[e] == 0:
        e += 1
    D1 = Dy[e:]
    ser = series_div(Py, D1, e)  # P/D = y^-e * ser + ...
    # coefficient of y^-k is ser[e-k]
    return [ser[e - k] for k in range(1, e + 1)]


def npoly_from_parts(parts):
    """sum_k c_k * [coefficient of x^n in 1/(1-x)^k] = sum_k c_k * C(n+k-1, k-1), as a polynomial in n."""
    deg = len(parts) - 1
    coeffs = [Fraction(0)] * (deg + 1)
    for k, c in enumerate(parts, start=1):
        # C(n+k-1, k-1) = prod_{i=1}^{k-1} (n+i) / (k-1)!
        poly = [Fraction(1)]
        for i in range(1, k):
            poly = [Fraction(0)] + poly
            for j in range(len(poly) - 1):
                poly[j] += i * poly[j + 1]
        f = factorial(k - 1)
        for j, v in enumerate(poly):
            coeffs[j] += c * v / f
    return coeffs


def ff(x, k):
    r = 1
    for i in range(k):
        r *= x - i
    return r


def main():
    res = json.load(open("result_q8.json"))
    P = [int(x) for x in res["P"]]
    D = [int(x) for x in res["D"]]
    # series
    N = 22
    a = series_div([Fraction(x) for x in P], [Fraction(x) for x in D], N)
    a = [int(x) for x in a]
    pairs = [l.split() for l in open("reference/q8_terms.txt") if l.strip() and not l.startswith("#")]
    assert [int(n) for n, _ in pairs] == list(range(1, len(pairs) + 1))
    terms = [int(v) for _, v in pairs]
    ok_terms = a[1:1 + len(terms)] == terms
    print(f"series a_8(1..{len(terms)}) vs reference/q8_terms.txt: {'MATCH' if ok_terms else 'MISMATCH'}")
    if not ok_terms:
        for n, (x, y) in enumerate(zip(a[1:], terms), start=1):
            if x != y:
                print(f"  n={n}: ours {x} ref {y}")
    # quasi-polynomial top coefficients
    p1 = npoly_from_parts(principal_part(P, D, 1))
    pm = npoly_from_parts(principal_part(P, D, -1))  # multiplied by (-1)^n
    g = lambda i: p1[16 - i] if 16 - i < len(p1) else Fraction(0)
    alt = lambda i: pm[16 - i] if 16 - i < len(pm) else Fraction(0)
    F6 = factorial(6)
    expect = [
        Fraction(1, factorial(8)),
        -Fraction(5, 3) / F6,
        Fraction(1, 2 * F6) * (Fraction(25, 9) * ff(6, 2) + Fraction(61, 6) * 6 + 3),
        -Fraction(1, 6 * F6) * (Fraction(125, 27) * ff(6, 4) + Fraction(305, 6) * ff(6, 3)
                                + Fraction(681, 5) * ff(6, 2) + 73 * 6 + 2),
    ]
    ok = True
    for i in range(4):
        m = g(i) == expect[i] and alt(i) == 0
        ok &= m
        print(f"gamma_{i} = {g(i)}  (CHZ {expect[i]}), (-1)^n part {alt(i)}: {'OK' if m else 'FAIL'}")
    c4 = alt(4) == 0
    print(f"gamma_4 = {g(4)}, (-1)^n part {alt(4)}: {'constant OK' if c4 else 'NOT constant'}")
    ok &= c4
    print(f"gamma_5 = {g(5)} + {alt(5)}*(-1)^n: period {'2' if alt(5) != 0 else '1'}")
    ok &= alt(5) != 0
    # no other root of unity may contribute to degree >= 11: multiplicities of Psi_m (m > 2) must be <= 11
    ex = {int(k): v for k, v in res["exponents"].items()}
    hi = {m: e for m, e in ex.items() if m > 2 and e > 11}
    print(f"other roots with multiplicity > 11: {hi or 'none'}")
    ok &= not hi
    print("ACCEPTANCE", "PASS" if ok and ok_terms else "FAIL")
    sys.exit(0 if ok and ok_terms else 1)


if __name__ == "__main__":
    main()
