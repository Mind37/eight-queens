// Ehrhart series of Q_F with respect to Λ_F:
//   placing (beneath–beyond) triangulation of Q, then Stanley's decomposition of tQ into the relatively open
//   faces of the triangulation; each open face σ contributes  Σ_{p ∈ Π°(σ)} z^{ht p} / Π_{v∈σ} (1 − z^{h_v}),
//   where Π°(σ) = {Σ λ_v w_v : 0 < λ_v <= 1} ∩ Z^{d+1} and w_v = (h_v u_v, h_v) is the primitive ray of vertex v.
//   The empty face contributes 1. Π°(σ) is enumerated through a diagonal (Smith-type) form of [w_v].
#pragma once
#include <map>
#include <unordered_map>
#include "vertices.hpp"
#include "gen.hpp"

// E(z) = Σ_sig num_sig(z) / Π_{h ∈ sig} (1 − z^h)
struct EhrhartSeries {
    std::map<std::vector<int>, std::vector<i64>> terms;
    void add(const std::vector<int>& sig, int height, i64 c = 1) {
        auto& v = terms[sig];
        if ((int)v.size() <= height) v.resize(height + 1, 0);
        v[height] += c;
    }
    // coefficients of E up to z^T (exact, i128)
    std::vector<i128> series(int T) const {
        std::vector<i128> out(T + 1, 0);
        for (auto& kv : terms) {
            std::vector<i128> s(T + 1, 0);
            for (int h = 0; h < (int)kv.second.size() && h <= T; h++) s[h] = kv.second[h];
            for (int den : kv.first)
                for (int t = den; t <= T; t++) s[t] += s[t - den];
            for (int t = 0; t <= T; t++) out[t] += s[t];
        }
        return out;
    }
};

struct EhrhartStats {
    long long verts = 0, simplices = 0, faces = 0, points = 0, lp_calls = 0;
    int maxden = 1;
};

static inline u128 pack_ids(const int* ids, int n) {
    u128 k = (u128)n;
    for (int i = 0; i < n; i++) k = (k << 12) | (u128)ids[i];
    return k;
}

// primitive normal of the hyperplane through the d given homogeneous vectors (each length d+1)
inline std::vector<i64> normal_of(const std::vector<const std::vector<i64>*>& W, int D /* = d+1 */) {
    int n = (int)W.size();  // = D-1
    std::vector<std::vector<i128>> A(n, std::vector<i128>(D));
    for (int i = 0; i < n; i++) for (int j = 0; j < D; j++) A[i][j] = (*W[i])[j];
    auto g128 = [](i128 a, i128 b) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { i128 t = a % b; a = b; b = t; } return a; };
    std::vector<int> pc;
    int r = 0;
    for (int c = 0; c < D && r < n; c++) {
        int p = -1;
        for (int i = r; i < n; i++) if (A[i][c] != 0) { p = i; break; }
        if (p < 0) continue;
        std::swap(A[r], A[p]);
        for (int i = 0; i < n; i++) {
            if (i == r || A[i][c] == 0) continue;
            i128 a = A[r][c], b = A[i][c], g = g128(a, b);
            a /= g; b /= g;
            i128 gg = 0;
            for (int j = 0; j < D; j++) { A[i][j] = A[i][j] * a - A[r][j] * b; gg = g128(gg, A[i][j]); }
            if (gg > 1) for (int j = 0; j < D; j++) A[i][j] /= gg;
        }
        pc.push_back(c);
        r++;
    }
    if (r != n) die("normal_of: degenerate facet");
    int fc = -1;
    std::vector<bool> isp(D, false);
    for (int c : pc) isp[c] = true;
    for (int c = 0; c < D; c++) if (!isp[c]) { fc = c; break; }
    // x_fc = L ; x_pc[i] = -A[i][fc] * L / A[i][pc[i]]
    i128 L = 1;
    for (int i = 0; i < n; i++) { i128 a = A[i][pc[i]] < 0 ? -A[i][pc[i]] : A[i][pc[i]]; L = L / g128(L, a) * a; }
    std::vector<i128> x(D, 0);
    x[fc] = L;
    for (int i = 0; i < n; i++) x[pc[i]] = -A[i][fc] * (L / A[i][pc[i]]);
    i128 g = 0;
    for (auto v : x) g = g128(g, v);
    std::vector<i64> out(D);
    for (int j = 0; j < D; j++) {
        i128 v = x[j] / g;
        if (v > (i128)INT64_MAX || v < -(i128)INT64_MAX) die("normal overflow");
        out[j] = (i64)v;
    }
    return out;
}

inline i128 dot(const std::vector<i64>& a, const std::vector<i64>& b) {
    i128 s = 0;
    for (size_t i = 0; i < a.size(); i++) s += (i128)a[i] * b[i];
    return s;
}

static const int MD = 2 * KMAX + 2;

// primitive normal through n = D-1 homogeneous vectors: fraction-free (Bareiss) Gauss–Jordan in i64,
// all divisions exact; returns false on overflow (caller falls back to the i128 routine).
inline bool normal_fast(const i64* const* rows, int D, i64* out) {
    int n = D - 1;
    i64 A[MD][MD];
    for (int i = 0; i < n; i++) for (int j = 0; j < D; j++) A[i][j] = rows[i][j];
    int pc[MD], r = 0;
    bool isp[MD] = {false};
    i64 prev = 1;
    for (int c = 0; c < D && r < n; c++) {
        int p = -1;
        for (int i = r; i < n; i++) if (A[i][c] != 0) { p = i; break; }
        if (p < 0) continue;
        if (p != r) for (int j = 0; j < D; j++) std::swap(A[r][j], A[p][j]);
        i64 pv = A[r][c];
        for (int i = 0; i < n; i++) {
            if (i == r) continue;
            i64 m = A[i][c];
            for (int j = 0; j < D; j++) {
                if (j == c) continue;
                i64 x, y, z;
                if (__builtin_mul_overflow(pv, A[i][j], &x) || __builtin_mul_overflow(m, A[r][j], &y) ||
                    __builtin_sub_overflow(x, y, &z))
                    return false;
                A[i][j] = z / prev;
            }
            A[i][c] = 0;
        }
        prev = pv;
        pc[r] = c; isp[c] = true;
        r++;
    }
    if (r != n) die("normal: degenerate facet");
    int fc = 0;
    while (isp[fc]) fc++;
    // now A[i][pc[i]] = prev (the determinant) up to the row's own scaling; solve x_pc[i] = -A[i][fc]/A[i][pc[i]]
    i64 L = 1;
    for (int i = 0; i < n; i++) {
        i64 a = A[i][pc[i]] < 0 ? -A[i][pc[i]] : A[i][pc[i]];
        i64 g = gcd64(L, a);
        if (__builtin_mul_overflow(L / g, a, &L)) return false;
    }
    for (int j = 0; j < D; j++) out[j] = 0;
    out[fc] = L;
    for (int i = 0; i < n; i++)
        if (__builtin_mul_overflow(-A[i][fc], L / A[i][pc[i]], &out[pc[i]])) return false;
    i64 g = 0;
    for (int j = 0; j < D; j++) g = gcd64(g, out[j]);
    for (int j = 0; j < D; j++) out[j] /= g;
    return true;
}

// open-addressing ridge table: key -> two facet ids (-1 = none); dead keys become tombstones
struct RidgeTable {
    std::vector<u128> key;
    std::vector<int> f0, f1;
    std::vector<uint8_t> st;  // 0 empty, 1 used, 2 tombstone
    size_t mask, used = 0;
    RidgeTable() { init(1 << 12); }
    void init(size_t c) { key.assign(c, 0); f0.assign(c, -1); f1.assign(c, -1); st.assign(c, 0); mask = c - 1; used = 0; }
    size_t find(u128 k) const {
        size_t h = U128Hash()(k) & mask;
        while (st[h]) {
            if (st[h] == 1 && key[h] == k) return h;
            h = (h + 1) & mask;
        }
        return (size_t)-1;
    }
    void grow() {
        std::vector<u128> ok; std::vector<int> o0, o1; std::vector<uint8_t> os;
        ok.swap(key); o0.swap(f0); o1.swap(f1); os.swap(st);
        size_t c = ok.size();
        size_t live = 0;
        for (size_t i = 0; i < c; i++) live += os[i] == 1;
        init(live * 4 > c ? c * 2 : c);
        for (size_t i = 0; i < c; i++)
            if (os[i] == 1) { size_t h = slot(ok[i]); f0[h] = o0[i]; f1[h] = o1[i]; }
    }
    size_t slot(u128 k) {  // find or insert
        if (4 * (used + 1) > 3 * key.size()) grow();
        size_t h = U128Hash()(k) & mask, tomb = (size_t)-1;
        while (st[h]) {
            if (st[h] == 1 && key[h] == k) return h;
            if (st[h] == 2 && tomb == (size_t)-1) tomb = h;
            h = (h + 1) & mask;
        }
        if (tomb != (size_t)-1) h = tomb; else used++;
        key[h] = k; st[h] = 1; f0[h] = -1; f1[h] = -1;
        return h;
    }
    void add(u128 k, int f) {
        size_t h = slot(k);
        if (f0[h] < 0) f0[h] = f; else if (f1[h] < 0) f1[h] = f; else die("ridge in three facets");
    }
    void remove(u128 k, int f) {
        size_t h = find(k);
        if (h == (size_t)-1) die("ridge missing");
        if (f0[h] == f) f0[h] = -1; else if (f1[h] == f) f1[h] = -1; else die("ridge/facet mismatch");
        if (f0[h] < 0 && f1[h] < 0) st[h] = 2;
    }
    int other(u128 k, int f) const {
        size_t h = find(k);
        if (h == (size_t)-1) return -1;
        return f0[h] == f ? f1[h] : f0[h];
    }
};

// Placing triangulation. Returns simplices as sorted vertex-id lists (each of size d+1); apex[t] is the vertex
// whose placement created simplex t (-1 for the initial simplex). Simplices of one step are contiguous.
inline std::vector<std::vector<int>> placing_triangulation(const std::vector<std::vector<i64>>& W, int d,
                                                          std::vector<int>* apex = nullptr) {
    int nv = (int)W.size(), D = d + 1;
    std::vector<std::vector<int>> simp;
    if (d == 0) { simp.push_back({0}); if (apex) apex->push_back(-1); return simp; }
    std::vector<int> order, rest;
    {
        Span S(D);
        for (int i = 0; i < nv; i++) {
            if ((int)order.size() < D && S.add(W[i].data())) order.push_back(i);
            else rest.push_back(i);
        }
        if ((int)order.size() != D) die("placing: polytope not full-dimensional");
        order.insert(order.end(), rest.begin(), rest.end());
    }
    std::vector<i64> ref(D, 0);
    {
        i64 L = 1;
        for (int i = 0; i < D; i++) { i64 h = W[order[i]][d]; L = L / gcd64(L, h) * h; }
        for (int i = 0; i < D; i++) {
            i64 f = L / W[order[i]][d];
            for (int j = 0; j < D; j++) ref[j] = addc(ref[j], mulc(f, W[order[i]][j]));
        }
    }
    std::vector<int> fv;      // d ids per facet
    std::vector<i64> fa;      // D coefficients per facet
    std::vector<char> alive;
    RidgeTable ridge;
    auto ridge_key = [&](const int* v, int skip) {
        int r[MD], n = 0;
        for (int j = 0; j < d; j++) if (j != skip) r[n++] = v[j];
        return pack_ids(r, n);
    };
    auto make_facet = [&](int* v) {
        std::sort(v, v + d);
        const i64* rows[MD];
        for (int j = 0; j < d; j++) rows[j] = W[v[j]].data();
        i64 a[MD];
        if (!normal_fast(rows, D, a)) {
            std::vector<const std::vector<i64>*> rr;
            for (int j = 0; j < d; j++) rr.push_back(&W[v[j]]);
            std::vector<i64> aa = normal_of(rr, D);
            for (int j = 0; j < D; j++) a[j] = aa[j];
        }
        i128 sdot = 0;
        for (int j = 0; j < D; j++) sdot += (i128)a[j] * ref[j];
        if (sdot == 0) die("placing: reference point on a facet hyperplane");
        if (sdot > 0) for (int j = 0; j < D; j++) a[j] = -a[j];
        int fid = (int)alive.size();
        fv.insert(fv.end(), v, v + d);
        fa.insert(fa.end(), a, a + D);
        alive.push_back(1);
        for (int skip = 0; skip < d; skip++) ridge.add(ridge_key(v, skip), fid);
    };
    {
        std::vector<int> s0(order.begin(), order.begin() + D);
        std::sort(s0.begin(), s0.end());
        simp.push_back(s0);
        if (apex) apex->push_back(-1);
        for (int skip = 0; skip < D; skip++) {
            int f[MD], n = 0;
            for (int j = 0; j < D; j++) if (j != skip) f[n++] = s0[j];
            make_facet(f);
        }
    }
    std::vector<int> vis;
    std::vector<char> isVis;
    std::vector<int> newf;  // d ids per new facet
    for (int t = D; t < nv; t++) {
        int p = order[t];
        const i64* wp = W[p].data();
        vis.clear();
        int nf = (int)alive.size();
        for (int f = 0; f < nf; f++) {
            if (!alive[f]) continue;
            const i64* a = &fa[(size_t)f * D];
            i128 sdot = 0;
            for (int j = 0; j < D; j++) sdot += (i128)a[j] * wp[j];
            if (sdot > 0) vis.push_back(f);
        }
        if (vis.empty()) die("placing: vertex not beyond any facet");
        isVis.assign(nf, 0);
        for (int f : vis) isVis[f] = 1;
        newf.clear();
        for (int f : vis) {
            const int* v = &fv[(size_t)f * d];
            std::vector<int> s(v, v + d);
            s.push_back(p);
            std::sort(s.begin(), s.end());
            simp.push_back(s);
            if (apex) apex->push_back(p);
            for (int skip = 0; skip < d; skip++) {
                int other = ridge.other(ridge_key(v, skip), f);
                if (other < 0) die("placing: ridge without neighbour");
                if (!isVis[other]) {
                    for (int j = 0; j < d; j++) if (j != skip) newf.push_back(v[j]);
                    newf.push_back(p);
                }
            }
        }
        for (int f : vis) {
            alive[f] = 0;
            const int* v = &fv[(size_t)f * d];
            for (int skip = 0; skip < d; skip++) ridge.remove(ridge_key(v, skip), f);
        }
        for (size_t i = 0; i < newf.size(); i += d) make_facet(&newf[i]);
    }
    return simp;
}

// Fixed-size diagonalisation (same algorithm as smith_diag): P A Q = diag(s); A is R x C with C <= R.
inline void smith_small(int R, int C, i64 A[MD][MD], i64 Q[MD][MD], i64* s) {
    for (int i = 0; i < C; i++) for (int j = 0; j < C; j++) Q[i][j] = (i == j);
    for (int t = 0; t < C; t++) {
        for (;;) {
            int br = -1, bc = -1;
            i64 bv = 0;
            for (int r = t; r < R; r++)
                for (int c = t; c < C; c++) {
                    i64 v = A[r][c] < 0 ? -A[r][c] : A[r][c];
                    if (v && (br < 0 || v < bv)) { br = r; bc = c; bv = v; }
                }
            if (br < 0) { for (int u = t; u < C; u++) s[u] = 0; return; }
            if (br != t) for (int c = 0; c < C; c++) std::swap(A[t][c], A[br][c]);
            if (bc != t) {
                for (int r = 0; r < R; r++) std::swap(A[r][t], A[r][bc]);
                for (int r = 0; r < C; r++) std::swap(Q[r][t], Q[r][bc]);
            }
            bool clean = true;
            i64 p = A[t][t];
            for (int r = t + 1; r < R; r++) {
                i64 m = A[r][t] / p;
                if (m) for (int c = t; c < C; c++) A[r][c] = addc(A[r][c], -mulc(m, A[t][c]));
                if (A[r][t]) clean = false;
            }
            for (int c = t + 1; c < C; c++) {
                i64 m = A[t][c] / p;
                if (m) {
                    for (int r = t; r < R; r++) A[r][c] = addc(A[r][c], -mulc(m, A[r][t]));
                    for (int r = 0; r < C; r++) Q[r][c] = addc(Q[r][c], -mulc(m, Q[r][t]));
                }
                if (A[t][c]) clean = false;
            }
            if (clean) break;
        }
        s[t] = A[t][t] < 0 ? -A[t][t] : A[t][t];
    }
}

// signature key: sorted heights packed 8 bits each (heights < 256), count in the top bits
inline u128 sig_key(const int* hs, int n) {
    int t[MD];
    for (int i = 0; i < n; i++) t[i] = hs[i];
    std::sort(t, t + n);
    u128 k = (u128)n;
    for (int i = 0; i < n; i++) { if (t[i] >= 256) die("height >= 256"); k = (k << 8) | (u128)t[i]; }
    return k;
}

// Count Π°(σ) for one face, adding to the per-signature buffer.
inline void open_face_points(const std::vector<std::vector<i64>>& W, const int* ids, int n, int D,
                             std::vector<i64>& buf, EhrhartStats& st) {
    i64 A[MD][MD], Q[MD][MD], s[MD];
    for (int i = 0; i < D; i++) for (int j = 0; j < n; j++) A[i][j] = W[ids[j]][i];
    smith_small(D, n, A, Q, s);
    i64 L = 1;
    for (int j = 0; j < n; j++) { if (s[j] <= 0) die("face: dependent generators"); L = L / gcd64(L, s[j]) * s[j]; }
    i64 hs[MD];
    for (int j = 0; j < n; j++) hs[j] = W[ids[j]][D - 1];
    if (L == 1) {  // unimodular face: the single point is λ = (1,...,1)
        i64 ht = 0;
        for (int j = 0; j < n; j++) ht += hs[j];
        if ((i64)buf.size() <= ht) buf.resize(ht + 1, 0);
        buf[ht]++;
        st.points++;
        return;
    }
    i64 step[MD][MD], num[MD], y[MD];
    for (int l = 0; l < n; l++) for (int i = 0; i < n; i++) step[l][i] = mulc(Q[i][l], L / s[l]);
    for (int i = 0; i < n; i++) { num[i] = 0; y[i] = 0; }
    for (;;) {
        i128 ht = 0;
        for (int i = 0; i < n; i++) {
            i64 r = num[i] % L;
            if (r <= 0) r += L;
            ht += (i128)r * hs[i];
        }
        if (ht % L != 0) die("face: non-integral height");
        i64 h = (i64)(ht / L);
        if ((i64)buf.size() <= h) buf.resize(h + 1, 0);
        buf[h]++;
        st.points++;
        int l = 0;
        while (l < n) {
            y[l]++;
            for (int i = 0; i < n; i++) num[i] += step[l][i];
            if (y[l] < s[l]) break;
            for (int i = 0; i < n; i++) num[i] -= mulc(s[l], step[l][i]);
            y[l] = 0;
            l++;
        }
        if (l == n) break;
    }
}

// open-addressing set of u128 (key 0 reserved as empty; our keys always have n >= 1 in the top bits)
struct FaceSet {
    std::vector<u128> t;
    size_t mask = 0, n = 0;
    void init(size_t cap) {
        size_t c = 1024;
        while (c < 2 * cap) c <<= 1;
        t.assign(c, 0);
        mask = c - 1;
        n = 0;
    }
    bool insert(u128 k) {
        if (2 * (n + 1) > t.size()) {
            std::vector<u128> old;
            old.swap(t);
            t.assign(old.size() * 2, 0);
            mask = t.size() - 1;
            n = 0;
            for (u128 x : old) if (x) insert(x);
        }
        size_t h = U128Hash()(k) & mask;
        while (t[h]) {
            if (t[h] == k) return false;
            h = (h + 1) & mask;
        }
        t[h] = k;
        n++;
        return true;
    }
};

// Stamped open-addressing set: entries from earlier steps count as empty.
struct StepSet {
    std::vector<u128> key;
    std::vector<uint32_t> stamp;
    uint32_t cur = 1;
    size_t n = 0, mask = 0;
    StepSet() { key.assign(1 << 12, 0); stamp.assign(1 << 12, 0); mask = (1 << 12) - 1; }
    void next_step() { cur++; n = 0; }
    bool insert(u128 k) {
        if (2 * (n + 1) > key.size()) {
            std::vector<u128> ok;
            std::vector<uint32_t> os;
            ok.swap(key); os.swap(stamp);
            key.assign(ok.size() * 2, 0); stamp.assign(ok.size() * 2, 0);
            mask = key.size() - 1;
            n = 0;
            for (size_t i = 0; i < ok.size(); i++) if (os[i] == cur) insert(ok[i]);
        }
        size_t h = U128Hash()(k) & mask;
        while (stamp[h] == cur) {
            if (key[h] == k) return false;
            h = (h + 1) & mask;
        }
        key[h] = k; stamp[h] = cur; n++;
        return true;
    }
};

struct SigBufs {
    struct Buf { std::vector<int> sig; std::vector<i64> cnt; };
    std::unordered_map<u128, Buf, U128Hash> m;
    std::vector<i64>& get(const int* hs, int n) {
        Buf& B = m[sig_key(hs, n)];
        if (B.sig.empty()) { B.sig.assign(hs, hs + n); std::sort(B.sig.begin(), B.sig.end()); }
        return B.cnt;
    }
    void flush(EhrhartSeries& E) {
        for (auto& kv : m) {
            auto& v = E.terms[kv.second.sig];
            const auto& c = kv.second.cnt;
            if (v.size() < c.size()) v.resize(c.size(), 0);
            for (size_t h = 0; h < c.size(); h++) v[h] += c[h];
        }
    }
};

// Group G_σ = Λ ∩ span / <w_σ> of a full simplex, as (support mask, height) of the representatives in [0,1)^D.
struct GroupElt { uint32_t supp; i64 ht; };
inline void simplex_group(const std::vector<std::vector<i64>>& W, const int* ids, int D, std::vector<GroupElt>& G) {
    G.clear();
    i64 A[MD][MD], Q[MD][MD], s[MD];
    for (int i = 0; i < D; i++) for (int j = 0; j < D; j++) A[i][j] = W[ids[j]][i];
    smith_small(D, D, A, Q, s);
    i64 L = 1;
    for (int j = 0; j < D; j++) { if (s[j] <= 0) die("simplex: dependent generators"); L = L / gcd64(L, s[j]) * s[j]; }
    if (L == 1) { G.push_back({0, 0}); return; }
    i64 hs[MD], step[MD][MD], num[MD], y[MD];
    for (int j = 0; j < D; j++) hs[j] = W[ids[j]][D - 1];
    for (int l = 0; l < D; l++) for (int i = 0; i < D; i++) step[l][i] = mulc(Q[i][l], L / s[l]);
    for (int i = 0; i < D; i++) { num[i] = 0; y[i] = 0; }
    for (;;) {
        i128 ht = 0;
        uint32_t supp = 0;
        for (int i = 0; i < D; i++) {
            i64 r = num[i] % L;
            if (r < 0) r += L;
            if (r) { supp |= 1u << i; ht += (i128)r * hs[i]; }
        }
        if (ht % L != 0) die("simplex: non-integral height");
        G.push_back({supp, (i64)(ht / L)});
        int l = 0;
        while (l < D) {
            y[l]++;
            for (int i = 0; i < D; i++) num[i] += step[l][i];
            if (y[l] < s[l]) break;
            for (int i = 0; i < D; i++) num[i] -= mulc(s[l], step[l][i]);
            y[l] = 0;
            l++;
        }
        if (l == D) break;
    }
}

// Stanley decomposition using one group per simplex and per-step face deduplication (see NOTES.md).
inline void count_faces_grouped(const std::vector<std::vector<i64>>& W, int d,
                                const std::vector<std::vector<int>>& simp, const std::vector<int>& apex,
                                EhrhartSeries& E, EhrhartStats& st) {
    int D = d + 1;
    StepSet seen;
    SigBufs bufs;
    std::vector<GroupElt> G;
    int ids[MD], hs[MD], sub[MD];
    int prevApex = -2;
    for (size_t t = 0; t < simp.size(); t++) {
        if (apex[t] != prevApex) { seen.next_step(); prevApex = apex[t]; }
        const auto& sv = simp[t];
        for (int j = 0; j < D; j++) { ids[j] = sv[j]; hs[j] = (int)W[sv[j]][D - 1]; }
        int apos = -1;
        for (int j = 0; j < D; j++) if (sv[j] == apex[t]) apos = j;
        if (apex[t] >= 0 && apos < 0) die("apex not in simplex");
        simplex_group(W, ids, D, G);
        for (uint32_t mask = 1; mask < (1u << D); mask++) {
            if (apos >= 0 && !(mask >> apos & 1)) continue;
            int n = 0;
            int fid[MD];
            for (int j = 0; j < D; j++) if (mask >> j & 1) { fid[n] = ids[j]; sub[n] = hs[j]; n++; }
            if (!seen.insert(pack_ids(fid, n))) continue;
            st.faces++;
            std::vector<i64>& buf = bufs.get(sub, n);
            i64 hmask = 0;
            for (int j = 0; j < D; j++) if (mask >> j & 1) hmask += hs[j];
            for (const GroupElt& g : G) {
                if (g.supp & ~mask) continue;
                i64 h = g.ht + hmask;
                for (int j = 0; j < D; j++) if (g.supp >> j & 1) h -= hs[j];
                if ((i64)buf.size() <= h) buf.resize(h + 1, 0);
                buf[h]++;
                st.points++;
            }
        }
    }
    bufs.flush(E);
}

struct EhrhartResult {
    EhrhartSeries E;
    EhrhartStats st;
    int d;
};

// Ehrhart series of Q = {u ∈ R^d : 0 <= r·u <= 1, r ∈ rows} w.r.t. Z^d (rows distinct).
inline EhrhartResult ehrhart_rows(const std::vector<std::vector<i64>>& rows, int d, bool per_face_method = false) {
    EhrhartResult R;
    R.d = d;
    Polytope P;
    P.d = d;
    P.rows = rows;
    enumerate_vertices(P);
    R.st.verts = (long long)P.verts.size();
    R.st.lp_calls = P.lp_calls;
    if (P.verts.size() >= 4096) die("too many vertices for 12-bit ids");
    std::vector<std::vector<i64>> W;
    for (auto& v : P.verts) {
        std::vector<i64> w = v.x;
        w.push_back(v.h);
        W.push_back(w);
        R.st.maxden = std::max<int>(R.st.maxden, (int)v.h);
    }
    std::vector<int> apex;
    auto simp = placing_triangulation(W, d, &apex);
    R.st.simplices = (long long)simp.size();
    R.E.add({}, 0);  // empty face
    if (!per_face_method) {
        count_faces_grouped(W, d, simp, apex, R.E, R.st);
        return R;
    }
    FaceSet seen;
    int D = d + 1;
    seen.init(simp.size() * 8);
    struct Buf { std::vector<int> sig; std::vector<i64> cnt; };
    std::unordered_map<u128, Buf, U128Hash> bufs;
    int ids[MD], hs[MD];
    for (auto& s : simp) {
        for (uint32_t mask = 1; mask < (1u << D); mask++) {
            int n = 0;
            for (int j = 0; j < D; j++) if (mask >> j & 1) ids[n++] = s[j];
            if (!seen.insert(pack_ids(ids, n))) continue;
            R.st.faces++;
            for (int j = 0; j < n; j++) hs[j] = (int)W[ids[j]][D - 1];
            Buf& B = bufs[sig_key(hs, n)];
            if (B.sig.empty()) { B.sig.assign(hs, hs + n); std::sort(B.sig.begin(), B.sig.end()); }
            open_face_points(W, ids, n, D, B.cnt, R.st);
        }
    }
    for (auto& kv : bufs) {
        auto& v = R.E.terms[kv.second.sig];
        const auto& c = kv.second.cnt;
        if (v.size() < c.size()) v.resize(c.size(), 0);
        for (size_t h = 0; h < c.size(); h++) v[h] += c[h];
    }
    return R;
}

// Matroid components of the rows (via fundamental circuits w.r.t. a greedy basis). Returns component id per row.
inline std::vector<int> row_components(const std::vector<std::vector<i64>>& rows, int d) {
    int m = (int)rows.size();
    std::vector<int> par(m);
    std::iota(par.begin(), par.end(), 0);
    std::function<int(int)> find = [&](int x) { return par[x] == x ? x : par[x] = find(par[x]); };
    std::vector<int> basis;
    Span S(d);
    for (int r = 0; r < m; r++) if (S.add(rows[r].data())) basis.push_back(r);
    int b = (int)basis.size();
    for (int r = 0; r < m; r++) {
        if (std::find(basis.begin(), basis.end(), r) != basis.end()) continue;
        // which basis rows appear in r's expression: r ∈ span(basis \ {e}) iff e's coefficient is 0
        for (int e = 0; e < b; e++) {
            Span T(d);
            for (int f = 0; f < b; f++) if (f != e) T.add(rows[basis[f]].data());
            if (!T.contains(rows[r].data())) par[find(r)] = find(basis[e]);
        }
    }
    std::vector<int> comp(m);
    for (int r = 0; r < m; r++) comp[r] = find(r);
    return comp;
}

inline EhrhartResult ehrhart_of(const Flat& F, int sublattice_test = 0, bool per_face_method = false,
                                bool use_products = true) {
    LatticeF L = lattice_of(F, sublattice_test);
    int d = L.d, N = L.N;
    std::vector<std::vector<i64>> rows;
    for (int c = 0; c < N; c++) rows.push_back(L.B[c]);
    std::sort(rows.begin(), rows.end());
    rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
    if (!use_products) return ehrhart_rows(rows, d, per_face_method);
    std::vector<int> comp = row_components(rows, d);
    std::vector<int> ids = comp;
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    if (ids.size() == 1) return ehrhart_rows(rows, d, per_face_method);
    // Product: Λ_F = ⊕ Λ_j, Q = Π Q_j. Factor j: the column lattice of its rows, basis from a diagonal form.
    EhrhartResult R;
    R.d = d;
    std::vector<EhrhartResult> fac;
    int Dsum = 0;
    for (int id : ids) {
        Mat Bj;
        for (size_t r = 0; r < rows.size(); r++) if (comp[r] == id) Bj.push_back(rows[r]);
        Mat Q;
        std::vector<i64> sdiag = smith_diag(Bj, Q);
        int dj = 0;
        for (i64 x : sdiag) if (x) dj++;
        // new rows = Bj * Q restricted to the first dj columns (the remaining columns are zero)
        std::vector<std::vector<i64>> rj;
        for (auto& row : Bj) {
            std::vector<i64> nr(dj, 0);
            for (int c = 0; c < (int)Q[0].size(); c++) {
                i64 acc = 0;
                for (int t = 0; t < d; t++) acc = addc(acc, mulc(row[t], Q[t][c]));
                if (c < dj) nr[c] = acc;
                else if (acc) die("product split: nonzero column beyond rank");
            }
            rj.push_back(nr);
        }
        std::sort(rj.begin(), rj.end());
        rj.erase(std::unique(rj.begin(), rj.end()), rj.end());
        fac.push_back(ehrhart_rows(rj, dj, per_face_method));
        Dsum += dj;
        R.st.verts += fac.back().st.verts; R.st.simplices += fac.back().st.simplices;
        R.st.faces += fac.back().st.faces; R.st.points += fac.back().st.points;
        R.st.lp_calls += fac.back().st.lp_calls;
        R.st.maxden = std::max(R.st.maxden, fac.back().st.maxden);
    }
    if (Dsum != d) die("product split: dimensions do not add up");
    // Denominator for the product: L(t) = Π L_j(t). Factor j has pole profile e^{(j)}_m = max over its signatures
    // of #{h : m | h}. A product of terms p_j(t) ζ_j^t has root of order dividing lcm(ord ζ_j) and degree
    // Σ deg p_j, so the product's profile is E_m = 1 + max Σ (e^{(j)}_{m_j} - 1) over tuples with m | lcm(m_j).
    // Cover it by (1 - z^{h_r}), h_r = lcm{m : E_m >= r}; then #{r : m | h_r} >= E_m.
    auto divs = [](i64 n) { std::vector<i64> v; for (i64 x = 1; x <= n; x++) if (n % x == 0) v.push_back(x); return v; };
    std::map<i64, int> E;
    {
        std::map<i64, int> states{{1, 0}};
        for (auto& f : fac) {
            std::map<i64, int> prof;
            for (auto& kv : f.E.terms) {
                std::map<i64, int> cnt;
                for (int h : kv.first) for (i64 m : divs(h)) cnt[m]++;
                for (auto& c : cnt) prof[c.first] = std::max(prof[c.first], c.second);
            }
            std::map<i64, int> nxt;
            for (auto& st : states)
                for (auto& pm : prof) {
                    i64 L2 = st.first / gcd64(st.first, pm.first) * pm.first;
                    int v = st.second + pm.second - 1;
                    auto it = nxt.find(L2);
                    if (it == nxt.end() || it->second < v) nxt[L2] = v;
                }
            states = nxt;
        }
        for (auto& st : states)
            for (i64 m : divs(st.first)) E[m] = std::max(E[m], st.second + 1);
    }
    int maxE = 0;
    for (auto& kv : E) maxE = std::max(maxE, kv.second);
    std::vector<int> sig;
    for (int r = 1; r <= maxE; r++) {
        i64 h = 1;
        for (auto& kv : E) if (kv.second >= r) h = h / gcd64(h, kv.first) * kv.first;
        sig.push_back((int)h);
    }
    std::sort(sig.begin(), sig.end());
    int T = 0;
    for (int h : sig) T += h;
    std::vector<i128> val(T, 1);
    for (auto& f : fac) {
        auto v = f.E.series(T - 1);
        for (int t = 0; t < T; t++) val[t] *= v[t];
    }
    std::vector<i128> num = val;  // multiply by Π (1 - z^h), truncate below T (the series is proper)
    for (int h : sig)
        for (int t = T - 1; t >= h; t--) num[t] -= num[t - h];
    for (int t = 0; t < T; t++) {
        if (num[t] == 0) continue;
        if (num[t] > (i128)INT64_MAX || num[t] < -(i128)INT64_MAX) die("product numerator overflow");
        R.E.add(sig, t, (i64)num[t]);
    }
    return R;
}
