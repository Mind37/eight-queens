#!/usr/bin/env python3
"""Validation step 2: lattice identities for all k <= K from the class tables.

Checks, per k:
  * every mu(F) is a nonzero integer with sign (-1)^codim F (Rota's sign theorem for geometric lattices);
  * the number of labelled connected flats = sum of orbit sizes 4 k!/|Aut| (an integer for every class);
  * the characteristic polynomial chi_k(t) = sum over all labelled flats mu(F) t^dim F, built from the connected
    classes by the exponential formula (dims add, mu multiplies over components), has alternating signs, nonzero
    coefficients in every dimension 2..2k, and chi_k(1) = sum mu = 0 for k >= 2.
Usage: lattice_identities.py K classdir
"""
import math
import sys


def main():
    K, d = int(sys.argv[1]), sys.argv[2]
    conn = {}  # j -> {dim: sum orbit*mu}
    ok_all = True
    for k in range(1, K + 1):
        poly, ncls, nlab, bad = {}, 0, 0, 0
        for line in open(f"{d}/classes_{k}.txt"):
            x, y, dd, a, naut, codim, mu = line.split()
            naut, codim, mu = int(naut), int(codim), int(mu)
            orb, r = divmod(4 * math.factorial(k), naut)
            if r or mu == 0 or (mu > 0) != (codim % 2 == 0):
                bad += 1
            ncls += 1
            nlab += orb
            dim = 2 * k - codim
            poly[dim] = poly.get(dim, 0) + orb * mu
        conn[k] = poly
        # chi_k via set partitions: chi_n = sum_j C(n-1, j-1) conn_j * chi_{n-j}  (polynomials in t, dims add)
        chi = {0: {0: 1}}
        for n in range(1, k + 1):
            acc = {}
            for j in range(1, n + 1):
                b = math.comb(n - 1, j - 1)
                for d1, c1 in conn[j].items():
                    for d2, c2 in chi[n - j].items():
                        acc[d1 + d2] = acc.get(d1 + d2, 0) + b * c1 * c2
            chi[n] = acc
        ch = chi[k]
        alt = all(ch.get(t, 0) != 0 and (ch[t] > 0) == ((2 * k - t) % 2 == 0) for t in range(2, 2 * k + 1))
        s = sum(ch.values())
        ok = bad == 0 and alt and (s == 0 if k >= 2 else s == 1)
        ok_all &= ok
        print(f"k={k}: {ncls} connected classes, {nlab} labelled connected flats, "
              f"labelled flats {sum(1 for _ in [])}" if False else
              f"k={k}: {ncls} connected classes, {nlab} labelled connected flats, mu sign/integrality failures {bad}, "
              f"chi alternates {alt}, chi(1) = {s} -> {'PASS' if ok else 'FAIL'}")
        print("   chi_%d(t) = " % k + " ".join(f"{ch[t]:+d}t^{t}" for t in sorted(ch, reverse=True)))
        byd = {}
        for line in open(f"{d}/classes_{k}.txt"):
            c = int(line.split()[5])
            byd[2 * k - c] = byd.get(2 * k - c, 0) + 1
        print("   connected classes by dimension:", dict(sorted(byd.items())))
    print("ALL PASS" if ok_all else "SOME FAIL")
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
