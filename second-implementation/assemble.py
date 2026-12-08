#!/usr/bin/env python3
"""Assemble a_q(n) from the connected sums C_1..C_q (files written by bin/ehrhart_all) and reduce to lowest terms.

Usage: assemble.py q cdir [--ref reference/gf_qQ.txt] [--json out.json] [--cgf outdir]

Exact integer / rational arithmetic only (Python int, fractions.Fraction). See NOTES.md §7 for the argument.
"""
import argparse
import json
import math
import sys
import time
from fractions import Fraction
from functools import reduce


def read_c(path):
    """-> list of (sig tuple, numerator list) ; C_k GF = x * sum num(x)/prod(1-x^h)."""
    terms = []
    with open(path) as f:
        lines = f.read().split("\n")
    i = 0
    while i < len(lines):
        if lines[i].startswith("sig "):
            s = lines[i][4:].strip()
            sig = () if s == "-" else tuple(int(t) for t in s.split(","))
            num = [int(t) for t in lines[i + 1].split()[1:]]
            while num and num[-1] == 0:
                num.pop()
            if num:
                terms.append((sig, num))
            i += 2
        else:
            i += 1
    return terms


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def phi(n):
    r, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0:
                m //= p
            r -= r // p
        p += 1
    if m > 1:
        r -= r // m
    return r


def lcm(a, b):
    return a // math.gcd(a, b) * b


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def pdivexact(a, b):
    """exact division of integer polynomials (b monic up to sign at x^0: b[0] = +-1)."""
    a = a[:]
    q = [0] * (len(a) - len(b) + 1)
    for i in range(len(q)):
        c = a[i]
        if c % b[0]:
            raise ValueError("inexact")
        c //= b[0]
        q[i] = c
        if c:
            for j, y in enumerate(b):
                a[i + j] -= c * y
    if any(a):
        raise ValueError("remainder")
    return q


_cyc = {}


def psi(m):
    """Psi_1 = 1 - x, Psi_m = Phi_m (m > 1); so 1 - x^h = prod_{m | h} Psi_m. Coefficients from x^0 upward."""
    if m in _cyc:
        return _cyc[m]
    p = [1] + [0] * (m - 1) + [-1]  # 1 - x^m
    for d in divisors(m):
        if d < m:
            p = pdivexact(p, psi(d))
    _cyc[m] = p
    return p


def pole_profile(terms):
    """upper bound on the multiplicity of Psi_m in the denominator: m -> e_m."""
    e = {}
    for sig, num in terms:
        cnt = {}
        for h in sig:
            for m in divisors(h):
                cnt[m] = cnt.get(m, 0) + 1
        for m, c in cnt.items():
            e[m] = max(e.get(m, 0), c)
    return e


def c_values(terms, T):
    """C_k(n) for n = 0..T: series of x * sum num/prod(1-x^h)."""
    out = [0] * (T + 1)
    for sig, num in terms:
        s = [0] * T
        for h, c in enumerate(num):
            if h < T:
                s[h] = c
        for den in sig:
            for t in range(den, T):
                s[t] += s[t - den]
        for t in range(T):
            out[t + 1] += s[t]
    return out


def binom(n, r):
    return math.comb(n, r)


def partitions_types(q):
    """integer partitions of q as lists of parts."""
    res = []

    def rec(n, mx, cur):
        if n == 0:
            res.append(cur[:])
            return
        for p in range(min(n, mx), 0, -1):
            cur.append(p)
            rec(n - p, p, cur)
            cur.pop()

    rec(q, q, [])
    return res


def denominator_bound(q, profiles):
    """E_m bound for N_q: N_q is a sum of products C_{j1}...C_{js} with j1+...+js = q.
    C_j(n) = sum_{zeta} p_{j,zeta}(n) zeta^n, zeta of order m in R_j, deg p <= e_m^{(j)} - 1.
    A product term has root prod zeta_i (order dividing lcm m_i) and degree <= sum (e_{m_i} - 1)."""
    E = {}
    for parts in partitions_types(q):
        # dynamic programming over factors: map lcm -> max degree sum
        states = {1: 0}
        for j in parts:
            new = {}
            for L, dg in states.items():
                for m, e in profiles[j].items():
                    L2 = lcm(L, m)
                    v = dg + e - 1
                    if new.get(L2, -1) < v:
                        new[L2] = v
            states = new
        for L, dg in states.items():
            for m in divisors(L):
                if E.get(m, -1) < dg + 1:
                    E[m] = dg + 1
    return E


def berlekamp_massey(seq):
    """exact BM over Q. Returns connection polynomial C (C[0] = 1) of minimal length L:
    sum_{i=0}^{L} C[i] s[n-i] = 0 for n >= L."""
    s = [Fraction(x) for x in seq]
    C, B = [Fraction(1)], [Fraction(1)]
    L, m, b = 0, 1, Fraction(1)
    for n in range(len(s)):
        d = s[n]
        for i in range(1, L + 1):
            if i < len(C):
                d += C[i] * s[n - i]
        if d == 0:
            m += 1
            continue
        coef = d / b
        T = C[:]
        need = len(B) + m
        if len(C) < need:
            C = C + [Fraction(0)] * (need - len(C))
        for i, x in enumerate(B):
            C[i + m] -= coef * x
        if 2 * L <= n:
            L, B, b, m = n + 1 - L, T, d, 1
        else:
            m += 1
    C = C[: L + 1] + [Fraction(0)] * max(0, L + 1 - len(C))
    return C, L


def berlekamp_massey_int(seq):
    """BM in exact integer arithmetic, via a fraction-free update (all quantities kept as integers by scaling
    the current connection polynomial; the scale is divided out at the end). Equivalent to berlekamp_massey."""
    s = list(seq)
    C, B = [1], [1]
    L, m, b = 0, 1, 1
    for n in range(len(s)):
        d = 0
        for i in range(0, min(L, len(C) - 1) + 1):
            d += C[i] * s[n - i]
        if d == 0:
            m += 1
            continue
        T = C[:]
        need = len(B) + m
        # C <- b*C - d*x^m*B
        C = [b * x for x in C] + [0] * max(0, need - len(C))
        for i, x in enumerate(B):
            C[i + m] -= d * x
        g = 0
        for x in C:
            g = math.gcd(g, x)
        if g > 1:
            C = [x // g for x in C]
        if 2 * L <= n:
            L, B, b, m = n + 1 - L, T, d, 1
            g = 0
            for x in B:
                g = math.gcd(g, x)
            # keep (B, b) scaled consistently: discrepancy b of B is relative to B's own scale
        else:
            m += 1
    C = C[: L + 1] + [0] * max(0, L + 1 - len(C))
    return C, L


def factor_psi(D, candidates):
    """exponents of Psi_m in D (D must be a product of them); exact division used only to *factor* D after BM."""
    rest = D[:]
    expo = {}
    for m in sorted(candidates):
        p = psi(m)
        while len(rest) >= len(p):
            try:
                rest = pdivexact(rest, p)
            except ValueError:
                break
            expo[m] = expo.get(m, 0) + 1
    if rest not in ([1], [-1]):
        raise SystemExit("D is not a product of cyclotomic factors from the bound")
    return expo


def prem_zero(a_, b_):
    """is a_ divisible by b_ in Q[x]? (coefficients low->high)"""
    a_ = [Fraction(x) for x in a_][::-1]
    bb = [Fraction(x) for x in b_][::-1]
    while len(a_) >= len(bb) and any(a_):
        c = a_[0] / bb[0]
        for i in range(len(bb)):
            a_[i] -= c * bb[i]
        a_.pop(0)
    return not any(a_)


def reduce_series(vals, E, label, extra_check=True):
    """vals: exact terms of a sequence whose GF is proper with denominator dividing prod Psi_m^{E_m}.
    Returns (P, D, expo) in lowest terms, D(0) = 1."""
    Bdeg = sum(phi(m) * e for m, e in E.items())
    need = 2 * Bdeg
    if len(vals) < need + 1:
        raise SystemExit(f"{label}: need {need} terms, have {len(vals)}")
    t1 = time.time()
    Cn, L = berlekamp_massey_int(vals[:need])
    if Cn[0] < 0:
        Cn = [-x for x in Cn]
    if any(x % Cn[0] for x in Cn):
        raise SystemExit(f"{label}: connection polynomial not integral after normalisation")
    D = [x // Cn[0] for x in Cn]
    while len(D) > 1 and D[-1] == 0:
        D.pop()
    if len(D) - 1 != L:
        raise SystemExit(f"{label}: degree of D ({len(D) - 1}) != linear complexity {L}")
    P = [sum(D[j] * vals[i - j] for j in range(0, min(i, len(D) - 1) + 1)) for i in range(L)]
    while P and P[-1] == 0:
        P.pop()
    for n in range(L, len(vals)):
        if sum(D[j] * vals[n - j] for j in range(len(D))) != 0:
            raise SystemExit(f"{label}: recurrence fails at n={n}")
    expo = factor_psi(D, E)
    for m, e in expo.items():
        if e > E.get(m, 0):
            raise SystemExit(f"{label}: exponent of Psi_{m} exceeds the bound")
        if prem_zero(P, psi(m)):
            raise SystemExit(f"{label}: P divisible by Psi_{m}: not lowest terms")
    print(f"  {label}: bound deg {Bdeg}, BM on {need} terms -> deg D = {L}, deg P = {len(P) - 1}, "
          f"verified on {len(vals)} terms ({time.time() - t1:.1f}s); D = {dict(sorted(expo.items()))}", flush=True)
    return P, D, expo


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("q", type=int)
    ap.add_argument("cdir")
    ap.add_argument("--ref")
    ap.add_argument("--json")
    ap.add_argument("--cgf", help="write the reduced GFs of C_1..C_q here (json)")
    ap.add_argument("--extra", type=int, default=40, help="extra terms used only to re-check the result")
    ap.add_argument("--cvals", action="append", default=[],
                    help="k:path - exact C_k(n), n = 0..T, one per line (from bin/cvalues)")
    args = ap.parse_args()
    q = args.q
    pre = {}
    for spec in args.cvals:
        kk, path = spec.split(":", 1)
        pre[int(kk)] = [int(x) for x in open(path)]
        print(f"  C_{kk}: {len(pre[int(kk)])} precomputed values from {path}", flush=True)
    t0 = time.time()
    C = {k: read_c(f"{args.cdir}/C_{k}.txt") for k in range(1, q + 1)}
    # 1. each C_k exactly, in lowest terms; its exact pole profile
    prof, cgf, vals = {}, {}, {}
    for k in range(1, q + 1):
        Ek = pole_profile(C[k])
        Bk = sum(phi(m) * e for m, e in Ek.items())
        if k in pre:
            if len(pre[k]) < 2 * Bk + args.extra + 1:
                raise SystemExit(f"C_{k}: precomputed values too short")
            vk = pre[k][: 2 * Bk + args.extra + 1]
        else:
            vk = c_values(C[k], 2 * Bk + args.extra)
        Pk, Dk, ek = reduce_series(vk, Ek, f"C_{k}")
        prof[k] = ek
        cgf[k] = (Pk, Dk, ek)
    if args.cgf:
        with open(args.cgf, "w") as fh:
            json.dump({str(k): {"P": [str(x) for x in v[0]], "D": [str(x) for x in v[1]],
                                "exponents": {str(m): e for m, e in sorted(v[2].items())}} for k, v in cgf.items()},
                      fh, indent=1)
    assert cgf[1][1] == [1, -3, 3, -1] and cgf[1][0] == [0, 1, 1], "C_1 GF != x(1+x)/(1-x)^3"
    # 2. bound for N_q from the exact profiles
    E = denominator_bound(q, prof)
    Bdeg = sum(phi(m) * e for m, e in E.items())
    print(f"q={q}: bound multiplicities {dict(sorted(E.items()))}; deg D_bound = {Bdeg}", flush=True)
    T = 2 * Bdeg + args.extra
    for k in range(1, q + 1):
        if k in pre:
            if len(pre[k]) < T + 1:
                raise SystemExit(f"C_{k}: precomputed values too short for the q bound")
            vals[k] = pre[k][: T + 1]
        else:
            vals[k] = c_values(C[k], T)
    N = [[1] * (T + 1)]
    for qq in range(1, q + 1):
        row = [0] * (T + 1)
        for j in range(1, qq + 1):
            bj = binom(qq - 1, j - 1)
            cj, nr = vals[j], N[qq - j]
            for n in range(T + 1):
                row[n] += bj * cj[n] * nr[n]
        N.append(row)
    f = math.factorial(q)
    a = []
    for n in range(T + 1):
        if N[q][n] % f:
            raise SystemExit(f"N_{q}({n}) not divisible by {q}!")
        a.append(N[q][n] // f)
    print(f"  a_{q}(0..12) = {a[:13]}", flush=True)
    P, D, expo = reduce_series(a, E, f"a_{q}")
    ok = None
    if args.ref:
        with open(args.ref) as fh:
            ls = fh.read().split("\n")
        rp = [int(x) for x in ls[0].split()]
        rd = [int(x) for x in ls[1].split()]
        while rp and rp[-1] == 0:
            rp.pop()
        ok = (rp == P and rd == D)
        print(f"  reference {args.ref}: {'MATCH' if ok else 'MISMATCH'}", flush=True)
    if args.json:
        with open(args.json, "w") as fh:
            json.dump({"q": q, "P": [str(x) for x in P], "D": [str(x) for x in D],
                       "exponents": {str(m): e for m, e in sorted(expo.items())}}, fh)
    print(f"  total {time.time() - t0:.1f}s")
    if ok is False:
        sys.exit(1)


if __name__ == "__main__":
    main()
