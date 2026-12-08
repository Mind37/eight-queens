"""Check the eight-queens result from its data files alone, without either implementation.

    python3 checks/verify_result.py

Reads results/result_q8.json (P, D, the cyclotomic exponents of D), results/queens8.json (the witnesses),
results/a_q8_M4763.txt (the engine's coefficients a(0..4762)) and checks/a252593_terms.txt, then checks:

  1. D = (1 - x)^17 * prod_{m >= 2} Phi_m^e over the stated exponents (so D(0) = 1), of degree 477, and these are
     exactly Kotesovec's conjectured exponents.
  2. deg P < deg D, and the power series of P/D equals a(0..4762) term for term.
  3. a(1..17) equal the terms listed in OEIS A252593 (direct counts by others), and a(18..21) equal the direct counts
     of checks/count_direct.cpp (results/logs/direct_counts_q8.log).
  4. a(n) for n <= 10 equal a direct backtracking count (independent of everything else here; a few seconds).
  5. For every factor Phi_m of D, the witness (p, r, v) has Phi_m(r) = 0 mod p and P(r) = v != 0 mod p, so Phi_m
     does not divide P (the witness lemma of the paper). With 1 this shows P/D is in lowest terms, so the least order
     of a linear recurrence for a(n) is 477.

What this does not check: that a(0..4762) are the true counts beyond the directly counted ones. That is the
content of the paper's method and of the two independent implementations. Pure Python, exact integers, no
dependencies.
"""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def poly_divexact(a, b):
    a = list(a)
    q = [0] * (len(a) - len(b) + 1)
    for k in range(len(q) - 1, -1, -1):
        c, r = divmod(a[k + len(b) - 1], b[-1])
        assert r == 0
        q[k] = c
        for j, y in enumerate(b):
            a[k + j] -= c * y
    assert not any(a), "division not exact"
    return q


def cyclotomic(m, cache={}):
    if m not in cache:
        p = [-1] + [0] * (m - 1) + [1]
        for d in range(1, m):
            if m % d == 0:
                p = poly_divexact(p, cyclotomic(d))
        cache[m] = p
    return cache[m]


def evalmod(p, r, mod):
    v = 0
    for c in reversed(p):
        v = (v * r + c) % mod
    return v


def series(P, D, n):
    assert D[0] == 1
    a = []
    for k in range(n):
        s = P[k] if k < len(P) else 0
        for j in range(1, min(k, len(D) - 1) + 1):
            s -= D[j] * a[k - j]
        a.append(s)
    return a


def kotesovec(q):
    F = [0, 1, 1]
    while len(F) <= q + 1:
        F.append(F[-1] + F[-2])
    e = {1: 2 * q + 1}
    for k in range(3, q + 1):
        for m in range(F[k - 1] + 1, F[k] + 1):
            e[m] = 2 * (q - k + 1)
    return e


def brute(n, q=8):
    """Sets of q squares on an n x n board, no two attacking: one queen per row, rows chosen in increasing order."""
    full = (1 << n) - 1
    count = 0

    def rec(row, k, cols, ld, rd):
        nonlocal count
        if k == q:
            count += 1
            return
        if n - row < q - k:
            return
        for r in range(row, n):
            d = r - row
            free = full & ~(cols | (ld << d) | (rd >> d))
            while free:
                b = free & -free
                free ^= b
                rec(r + 1, k + 1, cols | b, ((ld << d) | b) << 1, ((rd >> d) | b) >> 1)
            if n - r - 1 < q - k:
                break

    rec(0, 0, 0, 0, 0)
    return count


def main():
    res = json.loads((ROOT / "results/result_q8.json").read_text())
    P = [int(c) for c in res["P"]]
    D = [int(c) for c in res["D"]]
    exps = {int(m): int(e) for m, e in res["exponents"].items()}

    # 1
    prod = [1]
    for m, e in exps.items():
        phi = [-c for c in cyclotomic(1)] if m == 1 else cyclotomic(m)  # 1 - x for m = 1
        for _ in range(e):
            prod = poly_mul(prod, phi)
    assert prod == D, "D is not the stated cyclotomic product"
    assert len(D) - 1 == 477 and exps == kotesovec(8)
    print("1. D = (1-x)^17 prod Phi_m^e_m, degree 477, Kotesovec's exponents: ok")

    # 2
    a = [int(x) for x in (ROOT / "results/a_q8_M4763.txt").read_text().split()]
    assert len(P) - 1 < len(D) - 1
    assert series(P, D, len(a)) == a
    print(f"2. P/D reproduces the engine's {len(a)} coefficients a(0..{len(a) - 1}): ok")

    # 3
    known = {}
    for line in (ROOT / "checks/a252593_terms.txt").read_text().splitlines():
        if line and not line.startswith("#"):
            n, v = line.split()
            known[int(n)] = int(v)
    s = series(P, D, max(known) + 1)
    assert all(s[n] == v for n, v in known.items())
    print(f"3. a(1..17) = OEIS A252593 and a(18..21) = direct counts ({len(known)} terms): ok")

    # 4
    for n in range(0, 11):
        assert brute(n) == a[n], n
    print("4. a(0..10) = direct backtracking count: ok")

    # 5
    wit = json.loads((ROOT / "results/queens8.json").read_text())["witnesses"]
    wit = dict(wit) if isinstance(wit, list) else wit
    for m in exps:
        p, r, v = wit[str(m)]
        assert evalmod(cyclotomic(m), r, p) == 0
        assert evalmod(P, r, p) == v != 0
    print(f"5. {len(exps)} witnesses: no Phi_m of D divides P, so P/D is in lowest terms: ok")
    print("All checks passed. Least recurrence order: 477.")


if __name__ == "__main__":
    main()
