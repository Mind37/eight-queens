#!/usr/bin/env python3
"""Classes (S_k x V orbits) of all flats, k <= 8, by Burnside over V, from data/vimage.txt; and labelled flat counts
by the exponential formula. A flat is the multiset of its components (S_k-classes of connected flats); V acts on
the S-classes inside one V-class of image I as on V/I (fixed by g iff g in I, else swapped in pairs)."""
import math, sys
from collections import defaultdict
K = 8
img = defaultdict(lambda: defaultdict(int))  # j -> I-mask -> number of V-classes
for line in open("data/vimage.txt"):
    j, m, c = map(int, line.split())
    img[j][m] += c

def series_fixed(g):
    # product over cycles of 1/(1 - t^(len*size)), truncated at t^K
    f = [1] + [0] * K
    for j, d in img.items():
        for m, c in d.items():
            size_I = bin(m).count("1")
            if m >> g & 1:
                cyc, reps = j, (4 // size_I) * c      # fixed S-classes
            else:
                cyc, reps = 2 * j, (2 // size_I) * c  # 2-cycles
            for _ in range(reps) if reps < 50 else []:
                pass
            # multiply by (1 - t^cyc)^(-reps): coefficient of t^(cyc*i) is C(reps+i-1, i)
            g2 = [0] * (K + 1)
            for a in range(K + 1):
                if f[a] == 0:
                    continue
                i = 0
                while a + cyc * i <= K:
                    g2[a + cyc * i] += f[a] * math.comb(reps + i - 1, i)
                    i += 1
            f = g2
    return f

fix = [series_fixed(g) for g in range(4)]
# labelled counts via exponential formula
lab_conn = {}
for line in open("data/vimage.txt"):
    pass
conn_lab = defaultdict(int)
for j in range(1, K + 1):
    for line in open(f"data/c8/classes_{j}.txt"):
        conn_lab[j] += 4 * math.factorial(j) // int(line.split()[4])
tot = [1] + [0] * K
for n in range(1, K + 1):
    tot[n] = sum(math.comb(n - 1, j - 1) * conn_lab[j] * tot[n - j] for j in range(1, n + 1))
brute = {1: 1, 2: 6, 3: 93, 4: 3027, 5: 178276}
for k in range(1, K + 1):
    s = sum(f[k] for f in fix)
    assert s % 4 == 0
    conn = sum(img[k].values())
    chk = f"  (brute force: {brute[k]} {'OK' if brute[k] == tot[k] else 'MISMATCH'})" if k in brute else ""
    print(f"k={k}: classes of all flats {s // 4}, connected classes {conn}, labelled flats {tot[k]}, "
          f"labelled connected flats {conn_lab[k]}{chk}")
