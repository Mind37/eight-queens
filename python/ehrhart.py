"""Exact Ehrhart series of one polytope Q = F ∩ [0,1]^N, our own code, exact arithmetic.

A flat F is given by its four partitions of the queens. In block coordinates (one coordinate per distinct column
value and per distinct row value, N in all) F is a rational subspace containing both translations, with lattice
Λ = F ∩ Z^N and an integer basis K (N × d). In λ-coordinates, Q = {λ : 0 ≤ Kλ ≤ 1} and

    E(z) = Σ_{t≥0} #{λ ∈ Z^d : 0 ≤ Kλ ≤ t} z^t,   and L_F(n) = [z^(n-1)] E(z).

Method (all exact, integers and Fractions):
  1. Extreme rays of the cone C = {(λ,t) : 0 ≤ Kλ ≤ t} by the double-description method. Each primitive ray (λ,t)
     is a vertex λ/t of Q with denominator t.
  2. A pulling triangulation of C (fixed vertex order, recursion over facets, memoised by face).
  3. A half-open decomposition (Köppe–Verdoolaege): with a generic interior point y (lexicographic perturbation),
     simplex facet i is excluded when <n_i, y> < 0, so every lattice point of C lies in exactly one half-open cone.
  4. For each half-open simplicial cone with generators g_i, enumerate the fundamental parallelepiped (|det| points,
     residues via the Hermite normal form). Contribution: Σ_p z^deg(p) / Π (1 - z^deg(g_i)).

The result is kept as a dictionary {denominator multiset: numerator polynomial}; series() expands it.
Checks (main): the series matches brute-force counts for samples of classes of every dimension.
"""
import random
import sys
import time
from fractions import Fraction
from math import gcd

import numpy as np


# ---------------------------------------------------------------- integer linear algebra

def int_kernel(A, N):
    """Z-basis of {z in Z^N : A z = 0} by unimodular column operations."""
    m = [list(r) for r in A]
    U = [[int(i == j) for j in range(N)] for i in range(N)]
    c = 0
    for r in range(len(m)):
        if c >= N:
            break
        while True:
            nz = [j for j in range(c, N) if m[r][j] != 0]
            if not nz:
                break
            j0 = min(nz, key=lambda j: abs(m[r][j]))
            if j0 != c:
                for row in m:
                    row[c], row[j0] = row[j0], row[c]
                for row in U:
                    row[c], row[j0] = row[j0], row[c]
            done = True
            for j in range(c + 1, N):
                if m[r][j]:
                    q = m[r][j] // m[r][c]
                    for row in m:
                        row[j] -= q * row[c]
                    for row in U:
                        row[j] -= q * row[c]
                    if m[r][j]:
                        done = False
            if done:
                c += 1
                break
    return [[U[i][j] for i in range(N)] for j in range(c, N)]


def rank(vecs):
    """Exact rank of a list of integer vectors."""
    rows = [list(v) for v in vecs]
    if not rows:
        return 0
    n = len(rows[0])
    r = 0
    for col in range(n):
        p = next((i for i in range(r, len(rows)) if rows[i][col] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(r + 1, len(rows)):
            if rows[i][col]:
                a, b = rows[r][col], rows[i][col]
                rows[i] = [a * x - b * y for x, y in zip(rows[i], rows[r])]
                g = 0
                for x in rows[i]:
                    g = gcd(g, x)
                if g > 1:
                    rows[i] = [x // g for x in rows[i]]
        r += 1
        if r == len(rows):
            break
    return r


def primitive(v):
    g = 0
    for x in v:
        g = gcd(g, x)
    return [x // g for x in v] if g > 1 else list(v)


def inverse_frac(M):
    n = len(M)
    a = [[Fraction(x) for x in M[i]] + [Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for col in range(n):
        p = next(i for i in range(col, n) if a[i][col] != 0)
        a[col], a[p] = a[p], a[col]
        f = a[col][col]
        a[col] = [x / f for x in a[col]]
        for i in range(n):
            if i != col and a[i][col] != 0:
                g = a[i][col]
                a[i] = [x - g * y for x, y in zip(a[i], a[col])]
    return [row[n:] for row in a]


def det_adj(G):
    """Determinant and adjugate (integer) of a square integer matrix: adj @ G = det * I."""
    inv = inverse_frac(G)
    n = len(G)
    # det via Fraction elimination
    a = [[Fraction(x) for x in r] for r in G]
    det = Fraction(1)
    for col in range(n):
        p = next(i for i in range(col, n) if a[i][col] != 0)
        if p != col:
            a[col], a[p] = a[p], a[col]
            det = -det
        det *= a[col][col]
        for i in range(col + 1, n):
            if a[i][col] != 0:
                f = a[i][col] / a[col][col]
                a[i] = [x - f * y for x, y in zip(a[i], a[col])]
    d = int(det)
    adj = [[int(inv[i][j] * d) for j in range(n)] for i in range(n)]
    return d, adj


def hnf_diag(G):
    """Diagonal of a lower-triangular column Hermite form of G (columns = generators) and the form itself."""
    n = len(G)
    H = [list(r) for r in G]
    for i in range(n):
        while True:
            nz = [j for j in range(i, n) if H[i][j] != 0]
            j0 = min(nz, key=lambda j: abs(H[i][j]))
            if j0 != i:
                for row in H:
                    row[i], row[j0] = row[j0], row[i]
            done = True
            for j in range(i + 1, n):
                if H[i][j]:
                    q = H[i][j] // H[i][i]
                    for row in H:
                        row[j] -= q * row[i]
                    if H[i][j]:
                        done = False
            if done:
                break
        if H[i][i] < 0:
            for row in H:
                row[i] = -row[i]
    return H


# ---------------------------------------------------------------- the polytope of a flat

def flat_polytope(parts):
    """Block-coordinate constraint matrix and lattice basis K (list of d vectors of length N)."""
    xs, ys, ds, as_ = parts
    k = len(xs)
    xb = sorted(set(xs))
    yb = sorted(set(ys))
    bx = len(xb)
    N = bx + len(yb)
    X = {b: i for i, b in enumerate(xb)}
    Y = {b: bx + i for i, b in enumerate(yb)}
    A = []
    for fam, sgn in ((ds, -1), (as_, 1)):
        groups = {}
        for i in range(k):
            groups.setdefault(fam[i], []).append(i)
        for g in groups.values():
            for i, j in zip(g, g[1:]):
                row = [0] * N
                row[X[xs[i]]] += 1
                row[Y[ys[i]]] += sgn
                row[X[xs[j]]] -= 1
                row[Y[ys[j]]] -= sgn
                if any(row):
                    A.append(row)
    K = int_kernel(A, N)
    return A, K, N


# ---------------------------------------------------------------- 1. double description

def extreme_rays(rows, D):
    """Extreme rays of the pointed cone {y : row . y >= 0 for all rows}. Returns rays and tight bitmasks."""
    nr = len(rows)
    dot = lambda a, y: sum(p * q for p, q in zip(a, y))
    # initial independent rows
    init = []
    for i in range(nr):
        if rank([rows[j] for j in init] + [rows[i]]) > len(init):
            init.append(i)
        if len(init) == D:
            break
    assert len(init) == D, "cone not pointed"
    inv = inverse_frac([rows[i] for i in init])
    rays = []
    for j in range(D):
        col = [inv[i][j] for i in range(D)]
        den = 1
        for x in col:
            den = den * x.denominator // gcd(den, x.denominator)
        rays.append(primitive([int(x * den) for x in col]))
    tight = []
    for r in rays:
        m = 0
        for i in init:
            if dot(rows[i], r) == 0:
                m |= 1 << i
        tight.append(m)
    done = set(init)
    for a_i in range(nr):
        if a_i in done:
            continue
        a = rows[a_i]
        vals = [dot(a, r) for r in rays]
        pos = [i for i, v in enumerate(vals) if v > 0]
        neg = [i for i, v in enumerate(vals) if v < 0]
        zer = [i for i, v in enumerate(vals) if v == 0]
        new_rays = [rays[i] for i in pos + zer]
        new_tight = [tight[i] for i in pos] + [tight[i] | (1 << a_i) for i in zer]
        for p in pos:
            for q in neg:
                common = tight[p] & tight[q]
                if bin(common).count('1') < D - 2:
                    continue
                if any(u != p and u != q and (tight[u] & common) == common for u in range(len(rays))):
                    continue
                w = primitive([vals[p] * y - vals[q] * x for x, y in zip(rays[p], rays[q])])
                new_rays.append(w)
                new_tight.append(common | (1 << a_i))
        rays, tight = new_rays, new_tight
        done.add(a_i)
    # final tight sets over all rows
    tight = []
    for r in rays:
        m = 0
        for i in range(nr):
            if dot(rows[i], r) == 0:
                m |= 1 << i
        tight.append(m)
    return rays, tight


# ---------------------------------------------------------------- 2. pulling triangulation

class Triangulator:
    def __init__(self, rays, tight, nrows):
        self.rays = rays
        self.tight = tight
        self.nrows = nrows
        self.memo = {}
        self.rk = {}

    def rank_of(self, face):
        r = self.rk.get(face)
        if r is None:
            r = rank([self.rays[i] for i in face])
            self.rk[face] = r
        return r

    def facets(self, face):
        common = -1
        for i in face:
            common &= self.tight[i]
        rG = self.rank_of(face)
        seen = set()
        out = []
        for a in range(self.nrows):
            if (common >> a) & 1:
                continue
            S = frozenset(i for i in face if (self.tight[i] >> a) & 1)
            if not S or S in seen:
                continue
            seen.add(S)
            if self.rank_of(S) == rG - 1:
                out.append(S)
        return out

    def triangulate(self, face):
        t = self.memo.get(face)
        if t is not None:
            return t
        if len(face) == self.rank_of(face):
            t = [tuple(sorted(face))]
        else:
            v = min(face)
            t = []
            for S in self.facets(face):
                if v in S:
                    continue
                for s in self.triangulate(S):
                    t.append(tuple(sorted(s + (v,))))
        self.memo[face] = t
        return t


# ---------------------------------------------------------------- 3-4. half-open cones and parallelepipeds

def lex_sign(n, y0):
    """Sign of <n, y0 + eps e_0 + eps^2 e_1 + ...> for infinitesimal eps."""
    v = sum(a * b for a, b in zip(n, y0))
    if v:
        return 1 if v > 0 else -1
    for a in n:
        if a:
            return 1 if a > 0 else -1
    raise ValueError("zero normal")


def ehrhart(parts):
    """Return ({denominator tuple: {degree: count}}, info) for the Ehrhart series of Q_F."""
    A, K, N = flat_polytope(parts)
    d = len(K)
    D = d + 1
    # rows of C: (K_i, 0) >= 0 and (-K_i, 1) >= 0, K_i = row i of the N x d matrix
    Krows = [[K[j][i] for j in range(d)] for i in range(N)]
    rows = [kr + [0] for kr in Krows] + [[-x for x in kr] + [1] for kr in Krows]
    t0 = time.time()
    rays, tight = extreme_rays(rows, D)
    assert all(r[-1] > 0 for r in rays)
    t1 = time.time()
    T = Triangulator(rays, tight, len(rows))
    simplices = T.triangulate(frozenset(range(len(rays))))
    t2 = time.time()
    t_par = 0.0
    t_acc = 0.0
    y0 = [sum(r[i] for r in rays) for i in range(D)]
    out = {}
    sumdet = 0
    for s in simplices:
        G = [[rays[i][r] for i in s] for r in range(D)]  # columns = generators
        det, adj = det_adj(G)
        sgn = 1 if det > 0 else -1
        adet = abs(det)
        sumdet += adet
        degs = [rays[i][-1] for i in s]
        excl = [lex_sign([sgn * x for x in adj[i]], y0) < 0 for i in range(D)]
        H = hnf_diag(G)
        diag = [H[i][i] for i in range(D)]
        # residues x in the box prod [0, diag_i); coefficients c = adj x / det
        grids = np.meshgrid(*[np.arange(h, dtype=object) for h in diag], indexing='ij')
        X = np.stack([g.ravel() for g in grids])  # D x adet
        C = np.array(adj, dtype=object).dot(X) * sgn  # = adet * c
        F = C % adet
        for i in range(D):
            if excl[i]:
                F[i] = np.where(F[i] == 0, adet, F[i])
        degnum = np.array(degs, dtype=object).dot(F)
        ta = time.time()
        hist = {}
        for v in degnum:
            assert v % adet == 0
            dg = int(v // adet)
            hist[dg] = hist.get(dg, 0) + 1
        key = tuple(sorted(degs))
        acc = out.setdefault(key, {})
        for dg, c in hist.items():
            acc[dg] = acc.get(dg, 0) + c
        t_acc += time.time() - ta
    t_par = time.time() - t2 - t_acc
    info = dict(t_rays=t1 - t0, t_tri=t2 - t1, t_par=t_par, t_acc=t_acc,d=d, N=N, nrays=len(rays), nsimp=len(simplices), sumdet=sumdet, maxden=max(r[-1] for r in rays))
    return out, info, K


def series(E, T):
    """Expand {denominator tuple: numerator} to coefficients 0..T."""
    tot = [0] * (T + 1)
    for key, num in E.items():
        s = [0] * (T + 1)
        for dg, c in num.items():
            if dg <= T:
                s[dg] += c
        for m in key:
            for t in range(m, T + 1):
                s[t] += s[t - m]
        for t in range(T + 1):
            tot[t] += s[t]
    return tot


# ---------------------------------------------------------------- brute force

def brute(K, N, T):
    """#{λ in Z^d : 0 <= Kλ <= t} for t = 0..T, by enumerating the coordinates of a free set."""
    d = len(K)
    Km = [[K[j][i] for j in range(d)] for i in range(N)]
    # choose d coordinates whose rows of Km are independent: those coordinates determine λ (rationally)
    sel = []
    for i in range(N):
        if rank([Km[j] for j in sel] + [Km[i]]) > len(sel):
            sel.append(i)
        if len(sel) == d:
            break
    S = [Km[i] for i in sel]
    Sinv = inverse_frac(S)  # λ = Sinv z_sel
    den = 1
    for r in Sinv:
        for x in r:
            den = den * x.denominator // gcd(den, x.denominator)
    Sint = np.array([[int(x * den) for x in r] for r in Sinv], dtype=np.int64)
    Kn = np.array(Km, dtype=np.int64)
    out = []
    for t in range(T + 1):
        cnt = 0
        rng = np.arange(t + 1, dtype=np.int64)
        # chunk over the first selected coordinate
        for z0 in range(t + 1):
            grids = np.meshgrid(*([np.array([z0])] + [rng] * (d - 1)), indexing='ij')
            Z = np.stack([g.ravel() for g in grids])  # d x M
            L = Sint @ Z
            ok = np.all(L % den == 0, axis=0)
            L = L // den
            V = Kn @ L
            ok &= np.all((V >= 0) & (V <= t), axis=0)
            cnt += int(ok.sum())
        out.append(cnt)
    return out


def brute_z(A, N, T):
    """#{z in Z^N : A z = 0, 0 <= z <= t} for t = 0..T, from the constraint matrix alone (independent of K)."""
    rows = [[Fraction(x) for x in r] for r in A]
    piv = []
    r = 0
    for col in range(N):
        p = next((i for i in range(r, len(rows)) if rows[i][col] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        f = rows[r][col]
        rows[r] = [x / f for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col] != 0:
                g = rows[i][col]
                rows[i] = [x - g * y for x, y in zip(rows[i], rows[r])]
        piv.append(col)
        r += 1
    free = [c for c in range(N) if c not in piv]
    den = 1
    for i in range(r):
        for c in free:
            den = den * rows[i][c].denominator // gcd(den, rows[i][c].denominator)
    coef = np.array([[int(-rows[i][c] * den) for c in free] for i in range(r)], dtype=np.int64).reshape(r, len(free))
    out = []
    for t in range(T + 1):
        rng = np.arange(t + 1, dtype=np.int64)
        cnt = 0
        for z0 in range(t + 1):
            grids = np.meshgrid(*([np.array([z0])] + [rng] * (len(free) - 1)), indexing='ij')
            Z = np.stack([g.ravel() for g in grids])
            ok = np.ones(Z.shape[1], dtype=bool)
            if r:
                P = coef @ Z
                ok &= np.all(P % den == 0, axis=0)
                P //= den
                ok &= np.all((P >= 0) & (P <= t), axis=0)
            cnt += int(ok.sum())
        out.append(cnt)
    return out


def main():
    fn = sys.argv[1]
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    maxdim = int(sys.argv[4]) if len(sys.argv) > 4 else 9
    mindim = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    bydim = {}
    for line in open(fn):
        if line[0] == '#':
            continue
        f = line.rstrip('\n').split('\t')
        if f[4] != '1':
            continue
        parts = [list(map(int, s)) for s in f[5].split(';')]
        k = len(parts[0])
        bydim.setdefault(2 * k - int(f[1]), []).append(parts)
    rng = random.Random(seed)
    Tby = {2: 12, 3: 12, 4: 10, 5: 8, 6: 6, 7: 5, 8: 4, 9: 3}
    allok = True
    for dim in sorted(bydim):
        if dim > maxdim or dim < mindim:
            continue
        sample = rng.sample(bydim[dim], min(per, len(bydim[dim])))
        for parts in sample:
            t0 = time.time()
            E, info, K = ehrhart(parts)
            te = time.time() - t0
            T = Tby[dim]
            s = series(E, T)
            A, _, _ = flat_polytope(parts)
            b = brute_z(A, info['N'], T)
            ok = s == b
            allok &= ok
            print(f"dim {dim}: rays {info['nrays']}, simplices {info['nsimp']}, sum|det| {info['sumdet']}, "
                  f"max den {info['maxden']}, {te:.2f}s (rays {info['t_rays']:.2f}, tri {info['t_tri']:.2f}, "
                  f"par {info['t_par']:.2f}, acc {info['t_acc']:.2f})  t<= {T}: {'MATCH' if ok else 'MISMATCH'}"
                  + ("" if ok else f"\n   engine {s}\n   brute  {b}"), flush=True)
    print("ALL MATCH" if allok else "SOME MISMATCH")


if __name__ == "__main__":
    main()
