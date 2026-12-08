"""Canonical flats of the q-queens attack arrangement, exact Möbius weights
from class incidences, and the exponential formula, validated against brute force.

Setup. Queens i = 0..k-1 at (x_i, y_i). Hyperplanes, one per pair i<j and type t:
  t=0 x_i = x_j, t=1 y_i = y_j, t=2 x_i-y_i = x_j-y_j, t=3 x_i+y_i = x_j+y_j.
A flat is stored as its four partitions of the queens (who shares a column, row, diagonal, antidiagonal);
equivalently its closure mask M_F (all hyperplanes containing it).

Symmetry: relabelling queens (S_k) times the board symmetries. On the linear arrangement the 180-degree rotation
acts trivially; the rest acts on the four families as <(x y), (d a)>, so the group has order 4*k!.

Weights (Weisner's theorem, averaged over the atoms below F):
  mu(F) = -(1/|M_F|) * sum over lower covers x of F of mu(x) * (|M_F| - |M_x|).
Lower-cover counts by class come from upper covers by double counting:
  c([x], F) = |[x]| * u(x, [F]) / |[F]|.

Checks:
  A. labelled lattice (k <= 4): orbit sizes sum to the number of flats, and mu per labelled flat by the standard
     recursion agrees with the class value;
  B. multiplicativity: mu of a disconnected class equals the product of its components' mu (smaller-k tables);
  C. integrality of every c([x],F) and every mu;
  D. end to end: N_q(n) = q! a_q(n) rebuilt from connected classes by the exponential formula equals a brute-force
     count of nonattacking placements, for small n.

Rank arithmetic is mod P = 2^31 - 1. Every minor of the constraint matrix has |det| <= 2^(2k) (Hadamard: rows have
norm <= 2), far below P, so ranks mod P equal ranks over Q. L_F(n) uses exact rational elimination.
"""
import sys
import time
from fractions import Fraction
from itertools import permutations, product
from math import factorial, lcm

import numpy as np

P = 2**31 - 1
FAMILY_MAPS = [(0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2)]


class Arr:
    def __init__(self, k):
        self.k = k
        self.nv = 2 * k
        self.pairs = [(i, j) for i in range(k) for j in range(i + 1, k)]
        self.hyps = []  # (i, j, t)
        self.vecs = []
        for (i, j) in self.pairs:
            for t in range(4):
                v = [0] * self.nv
                xi, yi, xj, yj = i, k + i, j, k + j
                if t == 0:
                    v[xi], v[xj] = 1, -1
                elif t == 1:
                    v[yi], v[yj] = 1, -1
                elif t == 2:
                    v[xi], v[yi], v[xj], v[yj] = 1, -1, -1, 1
                else:
                    v[xi], v[yi], v[xj], v[yj] = 1, 1, -1, -1
                self.hyps.append((i, j, t))
                self.vecs.append(v)
        self.nh = len(self.hyps)
        self.hidx = {h: n for n, h in enumerate(self.hyps)}

    # ---- linear algebra mod P (fully reduced echelon basis) ----
    def reduce(self, v, basis):
        v = list(v)
        for p, row in basis:
            f = v[p]
            if f:
                v = [(a - f * b) % P for a, b in zip(v, row)]
        return v

    def insert(self, basis, v):
        r = self.reduce([a % P for a in v], basis)
        piv = next((j for j, a in enumerate(r) if a), -1)
        if piv < 0:
            return None
        inv = pow(r[piv], P - 2, P)
        r = [(a * inv) % P for a in r]
        nb = []
        for p, row in basis:
            f = row[piv]
            if f:
                row = [(a - f * b) % P for a, b in zip(row, r)]
            nb.append((p, row))
        nb.append((piv, r))
        return nb

    def basis_of_mask(self, mask):
        basis = []
        m = mask
        while m:
            h = (m & -m).bit_length() - 1
            m &= m - 1
            nb = self.insert(basis, self.vecs[h])
            if nb is not None:
                basis = nb
        return basis

    def closure(self, basis, start_mask):
        mask = start_mask
        for h in range(self.nh):
            if not (mask >> h) & 1:
                if not any(self.reduce(self.vecs[h], basis)):
                    mask |= 1 << h
        return mask

    # ---- partitions <-> mask ----
    def parts_of_mask(self, mask):
        k = self.k
        parts = []
        for t in range(4):
            par = list(range(k))

            def find(a):
                while par[a] != a:
                    par[a] = par[par[a]]
                    a = par[a]
                return a

            for n, (i, j) in enumerate(self.pairs):
                if (mask >> (4 * n + t)) & 1:
                    a, b = find(i), find(j)
                    if a != b:
                        par[a] = b
            parts.append(tuple(find(i) for i in range(k)))
        return parts

    def mask_of_parts(self, parts):
        mask = 0
        for n, (i, j) in enumerate(self.pairs):
            for t in range(4):
                if parts[t][i] == parts[t][j]:
                    mask |= 1 << (4 * n + t)
        return mask


def rgs(labels):
    seen = {}
    out = []
    for a in labels:
        if a not in seen:
            seen[a] = len(seen)
        out.append(seen[a])
    return tuple(out)


def components(parts, k):
    par = list(range(k))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    for t in range(4):
        first = {}
        for i in range(k):
            b = parts[t][i]
            if b in first:
                a, c = find(i), find(first[b])
                if a != c:
                    par[a] = c
            else:
                first[b] = i
    comps = {}
    for i in range(k):
        comps.setdefault(find(i), []).append(i)
    return sorted(comps.values())


def refine_colors(parts, k):
    """Isomorphism-invariant colour of each queen (iterated refinement)."""
    sizes = [{} for _ in range(4)]
    for t in range(4):
        for b in parts[t]:
            sizes[t][b] = sizes[t].get(b, 0) + 1
    col = [tuple(sizes[t][parts[t][i]] for t in range(4)) for i in range(k)]
    ranks = {c: r for r, c in enumerate(sorted(set(col)))}
    col = [ranks[c] for c in col]
    ncol = len(ranks)
    while True:
        new = []
        for i in range(k):
            sig = [col[i]]
            for t in range(4):
                sig.append(tuple(sorted(col[j] for j in range(k) if j != i and parts[t][j] == parts[t][i])))
            new.append(tuple(sig))
        ranks = {c: r for r, c in enumerate(sorted(set(new)))}
        col = [ranks[c] for c in new]
        if len(ranks) == ncol:
            return col
        ncol = len(ranks)


def canon(parts, k):
    """Return (code, stab) where code is the minimum image under the group and stab = |stabiliser|."""
    best = None
    stab = 0
    for fm in FAMILY_MAPS:
        q = [None] * 4
        for t in range(4):
            q[fm[t]] = parts[t]
        col = refine_colors(q, k)
        order = sorted(range(k), key=lambda i: col[i])
        cells = []
        for i in order:
            if cells and col[cells[-1][0]] == col[i]:
                cells[-1].append(i)
            else:
                cells.append([i])
        for choice in product(*[permutations(c) for c in cells]):
            seq = [i for c in choice for i in c]  # new position -> old queen
            code = tuple(rgs([q[t][i] for i in seq]) for t in range(4))
            if best is None or code < best:
                best, stab = code, 1
            elif code == best:
                stab += 1
    return best, stab


# ---------------- class enumeration ----------------

def enumerate_classes(k, log):
    A = Arr(k)
    G = 4 * factorial(k)
    t0 = time.time()
    classes = {}  # code -> dict
    bottom = tuple(tuple(range(k)) for _ in range(4))
    code0, st0 = canon(list(bottom), k)
    classes[code0] = dict(mask=0, rank=0, stab=st0, orbit=G // st0, up={})
    levels = [[code0]]
    ncovers = 0
    for r in range(2 * k - 2):
        nxt = []
        for code in levels[r]:
            c = classes[code]
            basis = A.basis_of_mask(c['mask'])
            covered = c['mask']
            for h in range(A.nh):
                if (covered >> h) & 1:
                    continue
                nb = A.insert(basis, A.vecs[h])
                cm = A.closure(nb, c['mask'] | (1 << h))
                covered |= cm
                ncovers += 1
                ccode, cst = canon(A.parts_of_mask(cm), k)
                if ccode not in classes:
                    cparts = [list(p) for p in ccode]
                    classes[ccode] = dict(mask=A.mask_of_parts(cparts), rank=r + 1, stab=cst,
                                          orbit=G // cst, up={})
                    nxt.append(ccode)
                c['up'][ccode] = c['up'].get(ccode, 0) + 1
        levels.append(nxt)
        if k >= 7:
            import resource
            rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30
            log(f"    k={k} rank {r + 1}: {len(nxt)} classes, covers so far {ncovers}, "
                f"{time.time() - t0:.0f}s, peak RSS {rss:.2f} GB")
    log(f"k={k}: classes per rank {[len(l) for l in levels]}, total {len(classes)}, "
        f"cover computations {ncovers}, {time.time() - t0:.1f}s")
    return A, classes, levels


def compute_mu(A, classes, levels, log):
    lower = {code: [] for code in classes}
    for xc, x in classes.items():
        for fc, u in x['up'].items():
            lower[fc].append((xc, u))
    bad = 0
    nmu = 0
    for r, lev in enumerate(levels):
        for fc in lev:
            F = classes[fc]
            if r == 0:
                F['mu'] = 1
                continue
            mF = bin(F['mask']).count('1')
            s = 0
            for xc, u in lower[fc]:
                x = classes[xc]
                num = x['orbit'] * u
                if num % F['orbit']:
                    bad += 1
                cnt = num // F['orbit']
                s += cnt * x['mu'] * (mF - bin(x['mask']).count('1'))
            if s % mF:
                bad += 1
            F['mu'] = -s // mF
            nmu += 1
    incid = sum(len(v) for v in lower.values())
    log(f"  mu computed for {nmu} classes; class incidences {incid}; integrality failures {bad}")
    return bad


# ---------------- lattice points L_F(n) ----------------

def lattice_counts(A, mask, ns):
    k, nv = A.k, A.nv
    rows = [list(map(Fraction, A.vecs[h])) for h in range(A.nh) if (mask >> h) & 1]
    # exact RREF
    piv = []
    m = rows
    r = 0
    for col in range(nv):
        pr = next((i for i in range(r, len(m)) if m[i][col] != 0), None)
        if pr is None:
            continue
        m[r], m[pr] = m[pr], m[r]
        f = m[r][col]
        m[r] = [a / f for a in m[r]]
        for i in range(len(m)):
            if i != r and m[i][col] != 0:
                g = m[i][col]
                m[i] = [a - g * b for a, b in zip(m[i], m[r])]
        piv.append(col)
        r += 1
    free = [c for c in range(nv) if c not in piv]
    D = 1
    for i in range(r):
        for c in free:
            D = lcm(D, m[i][c].denominator)
    coef = np.array([[int(-m[i][c] * D) for c in free] for i in range(r)], dtype=np.int64).reshape(r, len(free))
    out = []
    for n in ns:
        grids = np.meshgrid(*[np.arange(1, n + 1, dtype=np.int64)] * len(free), indexing='ij')
        fv = np.stack([g.ravel() for g in grids])  # (d, n^d)
        ok = np.ones(fv.shape[1], dtype=bool)
        if r:
            pv = coef @ fv  # D * pivot values
            ok &= np.all(pv % D == 0, axis=0)
            pv //= D
            ok &= np.all((pv >= 1) & (pv <= n), axis=0)
        out.append(int(ok.sum()))
    return out


def brute_N(q, n):
    """Ordered placements = q! * (number of q-sets of mutually nonattacking squares)."""
    sq = [(x, y) for x in range(n) for y in range(n)]
    cnt = 0

    def rec(start, chosen):
        nonlocal cnt
        if len(chosen) == q:
            cnt += 1
            return
        for s in range(start, len(sq)):
            x, y = sq[s]
            if all(x != a and y != b and x - y != a - b and x + y != a + b for a, b in chosen):
                chosen.append((x, y))
                rec(s + 1, chosen)
                chosen.pop()

    rec(0, [])
    return cnt * factorial(q)


# ---------------- labelled check (small k) ----------------

def labelled_check(k, A, classes, log):
    flats = {0: 0}
    frontier = [0]
    while frontier:
        new = []
        for mask in frontier:
            basis = A.basis_of_mask(mask)
            covered = mask
            for h in range(A.nh):
                if (covered >> h) & 1:
                    continue
                cm = A.closure(A.insert(basis, A.vecs[h]), mask | (1 << h))
                covered |= cm
                if cm not in flats:
                    flats[cm] = 0
                    new.append(cm)
        frontier = new
    order = sorted(flats, key=lambda m: bin(m).count('1'))
    mu = {}
    for F in order:
        mu[F] = 1 if F == 0 else -sum(mu[G] for G in mu if G != F and (G & F) == G)
    mism = 0
    for F in order:
        code, _ = canon(A.parts_of_mask(F), k)
        if classes[code]['mu'] != mu[F]:
            mism += 1
    tot = sum(c['orbit'] for c in classes.values())
    log(f"  labelled check k={k}: {len(flats)} labelled flats, orbit sum {tot}, mu mismatches {mism}")
    return len(flats) == tot and mism == 0


def main():
    qmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    enum_only = len(sys.argv) > 3 and sys.argv[3] == "enum"
    logf = open(f"test{'2' if enum_only else '1'}_q{qmax}.log", "w")

    def log(s):
        print(s, flush=True)
        logf.write(s + "\n")
        logf.flush()

    ns = list(range(1, nmax + 1))
    tables = {}
    C = {0: [0] * len(ns)}
    ok_all = True
    for k in range(1, qmax + 1):
        A, classes, levels = enumerate_classes(k, log)
        if compute_mu(A, classes, levels, log):
            ok_all = False
        if k <= 4:
            ok_all &= labelled_check(k, A, classes, log)
        # multiplicativity
        bad = 0
        nconn = 0
        conn = []
        for code, c in classes.items():
            comps = components(code, k)
            if len(comps) == 1:
                nconn += 1
                conn.append(code)
                continue
            prod_mu = 1
            for comp in comps:
                sub = [[code[t][i] for i in comp] for t in range(4)]
                sc, _ = canon(sub, len(comp))
                prod_mu *= tables[len(comp)][sc]
            if prod_mu != c['mu']:
                bad += 1
        log(f"  connected classes {nconn}; multiplicativity failures {bad}")
        ok_all &= bad == 0
        tables[k] = {code: c['mu'] for code, c in classes.items()}
        if enum_only:
            continue
        # connected contribution C_k(n)
        t0 = time.time()
        Ck = [0] * len(ns)
        maxdim = 0
        for code in conn:
            c = classes[code]
            maxdim = max(maxdim, 2 * k - c['rank'])
            L = lattice_counts(A, c['mask'], ns)
            for i in range(len(ns)):
                Ck[i] += c['orbit'] * c['mu'] * L[i]
        C[k] = Ck
        log(f"  C_{k}(n), n=1..{nmax}: {Ck}  (max connected dim {maxdim}, {time.time() - t0:.1f}s)")
        sys.stdout.flush()
    if enum_only:
        log("ENUMERATION ONLY: " + ("checks passed" if ok_all else "SOME CHECK FAILED"))
        return
    # exponential formula: N_q = sum_{j=1}^{q} binom(q-1, j-1) C_j N_{q-j}
    from math import comb
    N = {0: [1] * len(ns)}
    for q in range(1, qmax + 1):
        N[q] = [sum(comb(q - 1, j - 1) * C[j][i] * N[q - j][i] for j in range(1, q + 1)) for i in range(len(ns))]
        bf = [brute_N(q, n) for n in ns]
        match = N[q] == bf
        ok_all &= match
        log(f"q={q}: exp-formula N {N[q]}\n      brute force {bf}  {'MATCH' if match else 'MISMATCH'}")
    log("ALL CHECKS PASSED" if ok_all else "SOME CHECK FAILED")


if __name__ == "__main__":
    main()
