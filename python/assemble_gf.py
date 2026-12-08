"""Assembly, part 2: the exact generating function of a_q from the engine's output.

1. Pole orders. C_k's series has denominators Π(1 - z^m) over the engine's keys, so its poles are at roots of unity of
   order dividing some m in M_k (the m's that occur). N_q(n) is a sum over set partitions of the queens of pointwise
   products Π C_{k_i}(n); a pointwise product of quasi-polynomials has poles only at orders dividing an lcm of orders of
   its factors. So every pole of Σ N_q(n) z^n has order in R = divisors of {lcm(m_1..m_r) : k_1+..+k_r = q,
   m_i ∈ M_{k_i}}. As a quasi-polynomial of degree <= 2q (for n >= 1), its pole orders are <= 2q+1. Hence
   Σ_n a_q(n) z^n = P_full / D_bound with D_bound = Π_{d ∈ R} Φ_d^(2q+1) and deg P_full <= deg D_bound
   (one extra degree allows for the value at n = 0).
2. N_q(n) for n = 0..M, M = 2 deg D_bound + 2, exactly: residues from assemble_gf (C++), CRT (the primes' product
   exceeds twice a bound on |N_q(n)| derived from the engine's numerators). a_q(n) = N_q(n)/q! must be exact.
3. P_full = D_bound * S mod z^(deg D_bound + 1); check that D_bound * S has zero coefficients from deg D_bound + 1 to M
   (consistency of the whole computation with step 1).
4. Reduce: divide out each Φ_d from P_full and D_bound while it divides P_full exactly (integer polynomial division).
   What remains is in lowest terms by construction (every irreducible factor of D is some Φ_d, and none divides the
   reduced numerator). The least order of an eventual linear recurrence is deg D_red.
5. Compare with Kotěšovec's conjectured denominator, and for q = 7 with the published P/D.

Usage: python assemble_gf.py <q> [reference_PD.txt]
"""
import json
import os
import subprocess
import sys
from math import factorial, gcd, lcm


def load_keys(k):
    ms = set()
    for line in open(f"{os.environ.get('AG_PREFIX', 'engine_k')}{k}.txt"):
        if line[0] == '#':
            continue
        for x in line.split('\t')[0].split(','):
            ms.add(int(x))
    return ms


def partitions(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield []
        return
    for p in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - p, p):
            yield [p] + rest


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


# ---- integer polynomials (lists, index = degree) ----
def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def pdivmod_monic(a, b):
    """Divide a by monic integer polynomial b; returns (quotient, remainder)."""
    a = list(a)
    db = len(b) - 1
    if len(a) - 1 < db:
        return [0], a
    qt = [0] * (len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        c = a[i]
        if c:
            qt[i - db] = c
            for j in range(db + 1):
                a[i - db + j] -= c * b[j]
    rem = a[:db] if db else [0]
    return qt, rem


def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


_cyc = {}


def cyclo(n):
    if n not in _cyc:
        num = [-1] + [0] * (n - 1) + [1]
        for d in divisors(n)[:-1]:
            num, rem = pdivmod_monic(num, cyclo(d))
            assert not any(rem)
        _cyc[n] = trim(num)
    return _cyc[n]


def crt(res, primes):
    M = 1
    x = 0
    for r, p in zip(res, primes):
        # x = x mod M, combine with r mod p
        t = ((r - x) * pow(M, -1, p)) % p
        x += M * t
        M *= p
    if x > M // 2:
        x -= M
    return x


def kotesovec(q):
    F = [0, 1, 1]
    while len(F) <= q + 1:
        F.append(F[-1] + F[-2])
    e = {1: 2 * q + 1}
    for k in range(3, q + 1):
        for m in range(F[k - 1] + 1, F[k] + 1):
            e[m] = 2 * (q - k + 1)
    return e


def main():
    q = int(sys.argv[1])
    ref = sys.argv[2] if len(sys.argv) > 2 else None
    Mk = {k: load_keys(k) for k in range(1, q + 1)}
    lcms = set()
    for part in partitions(q):
        cur = {1}
        for k in part:
            cur = {lcm(a, b) for a in cur for b in Mk[k]}
        lcms |= cur
    R = sorted({d for L in lcms for d in divisors(L)})
    e0 = 2 * q + 1
    Dbound = [1]
    for d in R:
        for _ in range(e0):
            Dbound = pmul(Dbound, cyclo(d))
    degB = len(Dbound) - 1
    print(f"q={q}: largest vertex denominator per k: {[max(Mk[k]) for k in range(1, q + 1)]}")
    print(f"  possible pole orders R = {R}; D_bound = prod Phi_d^{e0}, degree {degB}")
    M = 2 * degB + 2
    tag = os.environ.get('AG_TAG', '')
    out = f"residues_q{q}{tag}.txt"
    subprocess.run(["./assemble_gf", str(q), str(M), out], check=True)
    lines = open(out).read().split('\n')
    primes = [int(x) for x in lines[0].split()]
    N = []
    for l in lines[1:]:
        if not l.strip():
            continue
        f = l.split()
        N.append(crt([int(x) for x in f[1:]], primes))
    assert len(N) == M + 1
    fq = factorial(q)
    assert all(x % fq == 0 for x in N), "N_q(n) not divisible by q!"
    a = [x // fq for x in N]
    assert all(x >= 0 for x in a), "negative count"
    print(f"  a_{q}(n), n = 0..15: {a[:16]}")
    # P_full and the consistency check
    prod = [0] * (M + 1)
    for i, c in enumerate(Dbound):
        if c:
            for n in range(0, M + 1 - i):
                prod[i + n] += c * a[n]
    tail_ok = all(x == 0 for x in prod[degB + 1:])
    print(f"  D_bound * S vanishes in degrees {degB + 1}..{M}: {tail_ok}")
    assert tail_ok
    P = trim(prod[:degB + 1])
    D = list(Dbound)
    exps = {}
    for d in R:
        e = e0
        while e > 0:
            qt, rem = pdivmod_monic(P, cyclo(d))
            if any(rem):
                break
            P = trim(qt)
            D, rem2 = pdivmod_monic(D, cyclo(d))
            assert not any(rem2)
            D = trim(D)
            e -= 1
        if e:
            exps[d] = e
    if D[0] < 0:
        D = [-x for x in D]
        P = [-x for x in P]
    degD = len(D) - 1
    print(f"  REDUCED: deg D = {degD}, deg P = {len(P) - 1}")
    print(f"  cyclotomic exponents: {exps}")
    conj = kotesovec(q)
    print(f"  Kotesovec conjecture: {conj}")
    print(f"  least recurrence order = deg D = {degD}; conjecture {'CONFIRMED' if exps == conj else 'DIFFERS'}")
    # lowest-terms certificate: no Phi_d with positive exponent divides P (checked exactly above; re-check)
    for d in exps:
        _, rem = pdivmod_monic(P, cyclo(d))
        assert any(rem), f"Phi_{d} still divides P"
    print("  lowest terms: verified (no Phi_d of D divides P, exact integer division)")
    if ref:
        rl = open(ref).read().split('\n')
        rP = trim([int(x) for x in rl[0].split()])
        rD = trim([int(x) for x in rl[1].split()])
        same = (rP == P and rD == D) or (rP == [-x for x in P] and rD == [-x for x in D])
        print(f"  identical to the reference P/D: {same}")
    json.dump({'q': q, 'P': [str(x) for x in P], 'D': [str(x) for x in D], 'exponents': exps,
               'deg_D': degD, 'possible_pole_orders': R, 'a_first': [str(x) for x in a[:40]]},
              open(f"result_q{q}{tag}.json", "w"))
    print(f"  wrote result_q{q}{tag}.json")


if __name__ == "__main__":
    main()
