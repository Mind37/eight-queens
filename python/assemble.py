"""Stage 2 assembly from the C++ engine's output (engine_k<k>.txt), q <= 6: same rigorous comparison as stage2.py
(agreement at n = 1..(2q+1)P with P the common period bound proves equality of the quasi-polynomials)."""
import json
import sys
from math import comb, factorial, lcm

from stage2 import expand, taylor


def load(k):
    g = {}
    for line in open(f"engine_k{k}.txt"):
        if line[0] == '#':
            continue
        key, nums = line.rstrip('\n').split('\t')
        g[tuple(int(x) for x in key.split(','))] = {int(a): int(b) for a, b in (e.split(':') for e in nums.split())}
    return g


qmax = int(sys.argv[1]) if len(sys.argv) > 1 else 6
Cgf = {k: load(k) for k in range(1, qmax + 1)}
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
                s[t + 1] += e[t]
        C[k] = s
    N = {0: [1] * (T + 1)}
    for qq in range(1, q + 1):
        N[qq] = [sum(comb(qq - 1, j - 1) * C[j][n] * N[qq - j][n] for j in range(1, qq + 1)) for n in range(T + 1)]
    a = taylor(ref['P'], ref['D'], T)
    ok = all(N[q][n] == factorial(q) * a[n] for n in range(T + 1))
    allok &= ok
    print(f"q={q}: period bound P={P_}, compared n=0..{T}: {'MATCH' if ok else 'MISMATCH'}", flush=True)
print("C++ ENGINE, q<=%d: ALL MATCH" % qmax if allok else "C++ ENGINE: MISMATCH")
