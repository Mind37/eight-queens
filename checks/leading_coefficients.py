"""Compare the top coefficients of the queens quasipolynomials with Chaiken-Hanusa-Zaslavsky.

    python3 checks/leading_coefficients.py

u_q(n) = sum_i gamma_i n^(2q-i) is the (unlabelled) count a_q(n). CHZ Part V (arXiv:1609.00853v5), Cor. 5.1:
  gamma_0 = 1/q!,  gamma_1 = -(5/3)/(q-2)!,
  gamma_2 = (25/9 (q-2)_2 + 61/6 (q-2) + 3) / (2! (q-2)!),
  gamma_3 = -(125/27 (q-2)_4 + 305/6 (q-2)_3 + 681/5 (q-2)_2 + 73 (q-2) + 2) / (3! (q-2)!),
gamma_0..gamma_4 constant in n, gamma_5 of period 2 (q >= 3). CHZ Part II (arXiv:1402.4880v3), Thm 5.1:
q! gamma_4 = sum_{k=2}^{8} theta_k (q)_k with theta_8 = (5/3)^4/4! and theta_2 = 0 for queens; the five unknowns
theta_3..theta_7 are solved from q = 3..7 and predict gamma_4 for q = 8.

gamma_i is read off the Laurent expansion of P/D at x = 1; the period of gamma_i is the lcm of the orders m whose
pole order in D is at least 2q - i + 1. Inputs: results/lower_q/gf_q*.txt (q <= 7) and results/result_q8.json.
"""
import json
from fractions import Fraction as Fr
from math import comb, factorial, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def ff(x, k):
    r = 1
    for j in range(k):
        r *= x - j
    return r


def chz(q):
    f = Fr(1, factorial(q - 2)); x = q - 2
    return [Fr(1, factorial(q)), -f * Fr(5, 3),
            f / 2 * (Fr(25, 9) * ff(x, 2) + Fr(61, 6) * x + 3),
            -f / 6 * (Fr(125, 27) * ff(x, 4) + Fr(305, 6) * ff(x, 3) + Fr(681, 5) * ff(x, 2) + 73 * x + 2)]


def divexact(a, b):
    a = a[:]; out = [0] * (len(a) - len(b) + 1)
    for i in range(len(out) - 1, -1, -1):
        c = a[i + len(b) - 1]; assert c % b[-1] == 0; c //= b[-1]; out[i] = c
        for j, bj in enumerate(b): a[i + j] -= c * bj
    return out if not any(a) else None


_cyc = {}
def Phi(m):
    if m not in _cyc:
        p = [-1] + [0] * (m - 1) + [1]
        for d in range(1, m):
            if m % d == 0: p = divexact(p, Phi(d))
        _cyc[m] = p
    return _cyc[m]


def load(q):
    if q == 8:
        d = json.loads((ROOT / "results/result_q8.json").read_text())
        return [int(c) for c in d["P"]], [int(c) for c in d["D"]]
    l = (ROOT / f"results/lower_q/gf_q{q}.txt").read_text().split("\n")
    return [int(c) for c in l[0].split()], [int(c) for c in l[1].split()]


def exponents(D):
    """Factor D completely into cyclotomic polynomials (asserting it does factor)."""
    ex = {}; m = 1; rest = D[:]
    while len(rest) > 1:
        assert m <= 1000
        while True:
            qt = divexact(rest, Phi(m))
            if qt is None: break
            rest = qt; ex[m] = ex.get(m, 0) + 1
        m += 1
    assert abs(rest[0]) == 1
    return ex


def top(q, P, D, e):
    Dp = D[:]
    for _ in range(e): Dp = divexact(Dp, [-1, 1])
    tay = lambda p: [sum(c * comb(i, j) for i, c in enumerate(p)) * (-1) ** j for j in range(e)]
    Pt, Dt = tay(P), tay(Dp)
    G = []
    for j in range(e):
        G.append((Fr(Pt[j]) - sum(G[i] * Dt[j - i] for i in range(j))) / Dt[0])
    G = [g * (-1) ** e for g in G]
    poly = [Fr(0)] * e
    for j in range(e):
        k = e - j; num = [Fr(1)]
        for i in range(1, k):
            num = [Fr(0)] + num
            for d in range(len(num) - 1): num[d] += i * num[d + 1]
        for d, c in enumerate(num): poly[d] += G[j] * c / factorial(k - 1)
    return [poly[2 * q - i] for i in range(2 * q + 1)]


g4 = {}
for q in range(2, 9):
    P, D = load(q)
    ex = exponents(D)
    g = top(q, P, D, ex[1])
    g4[q] = g[4]
    per = [lcm(*[m for m, v in ex.items() if m > 1 and v >= 2 * q - i + 1] or [1]) for i in range(7)]
    if q >= 3:
        ok = g[:4] == chz(q)
        print(f"q={q}: gamma_0..3 = {[str(x) for x in g[:4]]}  CHZ: {'MATCH' if ok else 'DIFFER'};"
              f" periods of gamma_0..6 = {per}; gamma_4 = {g[4]}")
        assert ok and per[:5] == [1] * 5 and per[5] == 2
th8 = Fr(5, 3) ** 4 / 24; ks = [3, 4, 5, 6, 7]
assert g4[2] == 0
A = [[Fr(ff(q, k)) for k in ks] + [factorial(q) * g4[q] - th8 * ff(q, 8)] for q in range(3, 8)]
for c in range(5):
    piv = next(r for r in range(c, 5) if A[r][c]); A[c], A[piv] = A[piv], A[c]
    for r in range(5):
        if r != c and A[r][c]:
            f = A[r][c] / A[c][c]; A[r] = [x - f * y for x, y in zip(A[r], A[c])]
th = [A[i][5] / A[i][i] for i in range(5)]
pred = (sum(t * ff(8, k) for t, k in zip(th, ks)) + th8 * ff(8, 8)) / factorial(8)
print(f"gamma_4(8) predicted from q = 3..7: {pred}; from P/D: {g4[8]}  {'MATCH' if pred == g4[8] else 'DIFFER'}")
assert pred == g4[8]
