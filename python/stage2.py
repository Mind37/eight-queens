"""Python, q <= 6: rebuild the q-queens counts from connected classes and the exact
Ehrhart engine, and compare with independent reference generating functions (Route B, ref_q<q>.json).

For each k <= qmax: enumerate classes (canon_flats.py), keep connected ones, compute each one's Ehrhart series
E_F(z) with ehrhart.py (cached by the collapsed flat: queens sharing a square give the same polytope), and form
  C_k(z) = Σ_n C_k(n) z^n = z · Σ_F |[F]| μ(F) E_F(z)          (board-size shift: L_F(n) = [z^(n-1)] E_F)
grouped by denominator Π(1 - z^m). Then N_q(n) = Σ_j binom(q-1, j-1) C_j(n) N_{q-j}(n), N_0 = 1, pointwise.

Proof of equality for all n: both N_q(n) and q! a_q(n) are quasi-polynomials in n >= 1 of degree <= 2q whose
period divides P = lcm of every m in the engine's denominators and in the reference D. Agreement at
n = 1 .. (2q+1)P therefore implies agreement for all n >= 1 (and both are 0 at n = 0).
"""
import json
import sys
import time
from math import comb, factorial, lcm

import canon_flats as cf
import ehrhart as eh


def collapse_key(parts, k):
    keep = []
    for a in range(k):
        if not any(parts[0][a] == parts[0][b] and parts[1][a] == parts[1][b] for b in keep):
            keep.append(a)
    sub = [[parts[t][a] for a in keep] for t in range(4)]
    code, _ = cf.canon(sub, len(keep))
    return len(keep), code


def expand(num, key, T):
    s = [0] * (T + 1)
    for dg, c in num.items():
        if dg <= T:
            s[dg] += c
    for m in key:
        for t in range(m, T + 1):
            s[t] += s[t - m]
    return s


def taylor(P, D, T):
    out = []
    for n in range(T + 1):
        v = P[n] if n < len(P) else 0
        for i in range(1, min(n, len(D) - 1) + 1):
            v -= D[i] * out[n - i]
        assert v % D[0] == 0
        out.append(v // D[0])
    return out


def main():
    qmax = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    log = open(f"stage2_q{qmax}.log", "w")

    def say(s):
        print(s, flush=True)
        log.write(s + "\n")
        log.flush()

    cache = {}
    Cgf = {}  # k -> {key: {deg: coeff}}  for Σ |[F]| μ E_F (before the z shift)
    for k in range(1, qmax + 1):
        t0 = time.time()
        A, classes, levels = cf.enumerate_classes(k, lambda s: None)
        cf.compute_mu(A, classes, levels, lambda s: None)
        acc = {}
        nconn = ncomp = 0
        tph = [0.0] * 4
        for code, c in classes.items():
            parts = [list(p) for p in code]
            if len(cf.components(code, k)) != 1:
                continue
            nconn += 1
            ck = collapse_key(parts, k)
            if ck not in cache:
                E, info, _ = eh.ehrhart(parts)
                cache[ck] = E
                ncomp += 1
                for i, ph in enumerate(('t_rays', 't_tri', 't_par', 't_acc')):
                    tph[i] += info[ph]
            w = c['orbit'] * c['mu']
            for key, num in cache[ck].items():
                a = acc.setdefault(key, {})
                for dg, v in num.items():
                    a[dg] = a.get(dg, 0) + w * v
        Cgf[k] = acc
        say(f"k={k}: {nconn} connected classes, {ncomp} new polytopes computed, {len(acc)} denominator types, "
            f"{time.time() - t0:.1f}s (rays {tph[0]:.1f}, tri {tph[1]:.1f}, par {tph[2]:.1f}, acc {tph[3]:.1f})")
    allok = True
    for q in range(2, qmax + 1):
        ref = json.load(open(f"ref_q{q}.json"))
        P_ = 1
        for k in range(1, q + 1):
            for key in Cgf[k]:
                for m in key:
                    P_ = lcm(P_, m)
        for m in ref['cyc']:
            P_ = lcm(P_, int(m))
        T = (2 * q + 1) * P_
        C = {}
        for k in range(1, q + 1):
            s = [0] * (T + 1)
            for key, num in Cgf[k].items():
                e = expand(num, key, T)
                for t in range(T):
                    s[t + 1] += e[t]  # z shift
            C[k] = s
        N = {0: [1] * (T + 1)}
        for qq in range(1, q + 1):
            N[qq] = [sum(comb(qq - 1, j - 1) * C[j][n] * N[qq - j][n] for j in range(1, qq + 1)) for n in range(T + 1)]
        a = taylor(ref['P'], ref['D'], T)
        ok = all(N[q][n] == factorial(q) * a[n] for n in range(T + 1))
        allok &= ok
        say(f"q={q}: period bound P={P_}, compared n=0..{T}: {'MATCH' if ok else 'MISMATCH'}"
            f"  (a_q(n) for n=1..12: {[N[q][n] // factorial(q) for n in range(1, min(13, T + 1))]})")
    say("STAGE 2 (q<=%d): ALL MATCH" % qmax if allok else "STAGE 2: MISMATCH")


if __name__ == "__main__":
    main()
