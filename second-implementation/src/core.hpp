// Core definitions: flats of the q-queens arrangement, closure, canonical form.
// Clean-room implementation (see ../SPEC.md, ../NOTES.md).
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <string>
#include <vector>

typedef long long i64;
typedef __int128 i128;
typedef unsigned __int128 u128;

static const int KMAX = 8;

[[noreturn]] inline void die(const char* msg) {
    fprintf(stderr, "FATAL: %s\n", msg);
    exit(1);
}
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "%s:%d: ", __FILE__, __LINE__); die("check failed: " #c); } } while (0)

inline i64 gcd64(i64 a, i64 b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { i64 t = a % b; a = b; b = t; }
    return a;
}

// Forms: 0 = x, 1 = y, 2 = d = x - y, 3 = a = x + y.
// Coordinates: x_i -> 2i, y_i -> 2i+1.
inline void form_vec(int f, int i, i64* v /* length 2k, zeroed by caller */, int sign) {
    if (f == 0) v[2 * i] += sign;
    else if (f == 1) v[2 * i + 1] += sign;
    else if (f == 2) { v[2 * i] += sign; v[2 * i + 1] -= sign; }
    else { v[2 * i] += sign; v[2 * i + 1] += sign; }
}

// Row-echelon span over Q, kept fraction-free in int64 with gcd normalisation.
struct Span {
    int n = 0, r = 0;
    i64 row[2 * KMAX][2 * KMAX];
    int piv[2 * KMAX];
    explicit Span(int n_ = 0) : n(n_) {}
    static void normalize(i64* v, int n) {
        i64 g = 0;
        for (int c = 0; c < n; c++) g = gcd64(g, v[c]);
        if (g > 1) for (int c = 0; c < n; c++) v[c] /= g;
    }
    // reduce v against rows; returns true if v becomes zero
    bool reduce(i64* v) const {
        for (int t = 0; t < r; t++) {
            int p = piv[t];
            if (v[p] == 0) continue;
            i64 a = row[t][p], b = v[p];
            i64 g = gcd64(a, b);
            a /= g; b /= g;
            for (int c = 0; c < n; c++) {
                i64 nv;
                if (__builtin_mul_overflow(v[c], a, &nv)) die("Span overflow");
                i64 m;
                if (__builtin_mul_overflow(row[t][c], b, &m)) die("Span overflow");
                if (__builtin_sub_overflow(nv, m, &v[c])) die("Span overflow");
            }
            normalize(v, n);
        }
        for (int c = 0; c < n; c++) if (v[c]) return false;
        return true;
    }
    bool contains(const i64* v0) const {
        i64 v[2 * KMAX];
        memcpy(v, v0, sizeof(i64) * n);
        return reduce(v);
    }
    bool add(const i64* v0) {
        i64 v[2 * KMAX];
        memcpy(v, v0, sizeof(i64) * n);
        if (reduce(v)) return false;
        int p = 0;
        while (v[p] == 0) p++;
        if (v[p] < 0) for (int c = 0; c < n; c++) v[c] = -v[c];
        memcpy(row[r], v, sizeof(i64) * n);
        piv[r] = p;
        r++;
        return true;
    }
};

// A flat on k labelled queens, stored as four set partitions.
// lab[f][i] = smallest queen index in i's block of form f.
struct Flat {
    int k = 0;
    uint8_t lab[4][KMAX];
    void init_free(int k_) {
        k = k_;
        for (int f = 0; f < 4; f++) for (int i = 0; i < KMAX; i++) lab[f][i] = (uint8_t)i;
    }
    bool same(int f, int i, int j) const { return lab[f][i] == lab[f][j]; }
    u128 key() const {
        u128 x = (u128)k;
        for (int f = 0; f < 4; f++)
            for (int i = 0; i < k; i++) x = (x << 3) | lab[f][i];
        return x;
    }
    // number of pair-equations (hyperplanes) containing the flat
    int nhyp() const {
        int s = 0;
        for (int f = 0; f < 4; f++)
            for (int i = 0; i < k; i++)
                for (int j = i + 1; j < k; j++) s += same(f, i, j);
        return s;
    }
    // build the equation span (rank = codimension)
    Span span() const {
        Span S(2 * k);
        i64 v[2 * KMAX];
        for (int f = 0; f < 4; f++)
            for (int j = 0; j < k; j++)
                if (lab[f][j] != j) {
                    memset(v, 0, sizeof v);
                    form_vec(f, lab[f][j], v, 1);
                    form_vec(f, j, v, -1);
                    S.add(v);
                }
        return S;
    }
    int codim() const { return span().r; }
    std::string str() const {
        std::string s;
        const char* nm = "xyda";
        for (int f = 0; f < 4; f++) {
            s += nm[f];
            s += ':';
            for (int i = 0; i < k; i++) s += char('0' + lab[f][i]);
            s += ' ';
        }
        return s;
    }
};

// Union-find style relabel to "smallest member" labels.
inline void normalize_labels(uint8_t* lab, int k) {
    uint8_t mp[KMAX];
    for (int i = 0; i < KMAX; i++) mp[i] = 255;
    for (int i = 0; i < k; i++) {
        if (mp[lab[i]] == 255) mp[lab[i]] = (uint8_t)i;
        lab[i] = mp[lab[i]];
    }
}

// Closure: the flat cut out by the given span (all pair hyperplanes containing ∩ = rows of S in span).
inline Flat flat_from_span(const Span& S, int k) {
    Flat F;
    F.init_free(k);
    i64 v[2 * KMAX];
    for (int f = 0; f < 4; f++)
        for (int j = 1; j < k; j++)
            for (int i = 0; i < j; i++) {
                memset(v, 0, sizeof v);
                form_vec(f, i, v, 1);
                form_vec(f, j, v, -1);
                if (S.contains(v)) { F.lab[f][j] = F.lab[f][i]; break; }
            }
    return F;
}

// Closure of a flat plus one extra hyperplane (f, i, j).
inline Flat closure_add(const Flat& F, int f, int i, int j) {
    Span S = F.span();
    i64 v[2 * KMAX];
    memset(v, 0, sizeof v);
    form_vec(f, i, v, 1);
    form_vec(f, j, v, -1);
    S.add(v);
    return flat_from_span(S, F.k);
}

// Link graph: i ~ j if they share a block in some form.
inline uint32_t link_mask(const Flat& F, int i) {
    uint32_t m = 0;
    for (int j = 0; j < F.k; j++)
        if (j != i)
            for (int f = 0; f < 4; f++)
                if (F.same(f, i, j)) { m |= 1u << j; break; }
    return m;
}
// connected components of the link graph, returned as bitmasks
inline std::vector<uint32_t> components(const Flat& F) {
    std::vector<uint32_t> out;
    uint32_t seen = 0, all = (1u << F.k) - 1;
    uint32_t adj[KMAX];
    for (int i = 0; i < F.k; i++) adj[i] = link_mask(F, i);
    while (seen != all) {
        int s = __builtin_ctz(all & ~seen);
        uint32_t comp = 1u << s, frontier = comp;
        while (frontier) {
            int v = __builtin_ctz(frontier);
            frontier &= frontier - 1;
            uint32_t nb = adj[v] & ~comp;
            comp |= nb;
            frontier |= nb;
        }
        seen |= comp;
        out.push_back(comp);
    }
    return out;
}
inline bool is_connected(const Flat& F) {
    return F.k <= 1 || components(F).size() == 1;
}
// restrict a flat to the queens in mask (relabelled 0..m-1 in increasing order)
inline Flat restrict_to(const Flat& F, uint32_t mask) {
    int idx[KMAX], m = 0;
    for (int i = 0; i < F.k; i++) if (mask >> i & 1) idx[m++] = i;
    Flat G;
    G.init_free(m);
    for (int f = 0; f < 4; f++) {
        for (int a = 0; a < m; a++) G.lab[f][a] = F.lab[f][idx[a]];
        normalize_labels(G.lab[f], m);
    }
    return G;
}

// ---------------------------------------------------------------------------------------------
// Canonical form by individualisation–refinement on the queen/block incidence structure.
// Group: S_k (queens) x V, V = {id, swap(x,y), swap(d,a), both} acting on forms (D4 mod 180° rotation).

static const int FORMPERM[4][4] = {{0, 1, 2, 3}, {1, 0, 2, 3}, {0, 1, 3, 2}, {1, 0, 3, 2}};

struct CanonResult {
    Flat canon;               // canonical representative
    u128 code;                // canon.key()
    int naut;                 // |Aut| in S_k x V
    // all minimal leaves: (g, lambda) with lambda[queen] = canonical position
    std::vector<std::pair<int, std::array<uint8_t, KMAX>>> leaves;
};

namespace canon_detail {

struct Ctx {
    int k;
    uint8_t lab[4][KMAX];  // permuted flat (forms already permuted by g)
    int g;
    bool have_best = false;
    u128 best;
    std::vector<std::pair<int, std::array<uint8_t, KMAX>>>* leaves;
    bool keep_leaves;
    int nbest = 0;
    uint8_t twin[KMAX];  // twin[i] = smallest queen with identical memberships in all four forms
};

// Refine an ordered partition given as colour[] (ints, smaller = earlier cell) to an equitable one.
// Returns colours renumbered 0..(cells-1).
inline int refine(const Ctx& C, int* col) {
    int k = C.k;
    // renumber first
    auto renumber = [&](int* c) {
        int vals[KMAX], n = 0;
        for (int i = 0; i < k; i++) vals[n++] = c[i];
        std::sort(vals, vals + n);
        n = (int)(std::unique(vals, vals + n) - vals);
        for (int i = 0; i < k; i++) c[i] = (int)(std::lower_bound(vals, vals + n, c[i]) - vals);
        return n;
    };
    int ncell = renumber(col);
    while (ncell < k) {
        // signature: (col, for f: sorted colours of the other members of i's f-block)
        // encode as an integer vector, compare lexicographically
        std::array<uint64_t, 5> sig[KMAX];
        for (int i = 0; i < k; i++) {
            sig[i][0] = (uint64_t)col[i];
            for (int f = 0; f < 4; f++) {
                // multiset of colours (counts per colour, base 9 digits since k<=8)
                uint64_t cnt[KMAX] = {0};
                for (int j = 0; j < k; j++)
                    if (j != i && C.lab[f][j] == C.lab[f][i]) cnt[col[j]]++;
                uint64_t h = 0;
                for (int c = 0; c < k; c++) h = h * 9 + cnt[c];
                sig[i][1 + f] = h;
            }
        }
        std::array<uint64_t, 5> s2[KMAX];
        for (int i = 0; i < k; i++) s2[i] = sig[i];
        std::sort(s2, s2 + k);
        int n = (int)(std::unique(s2, s2 + k) - s2);
        if (n == ncell) break;
        for (int i = 0; i < k; i++) col[i] = (int)(std::lower_bound(s2, s2 + n, sig[i]) - s2);
        ncell = n;
    }
    return ncell;
}

inline u128 leaf_code(const Ctx& C, const int* col) {
    // queen i goes to position col[i]
    int inv[KMAX];
    for (int i = 0; i < C.k; i++) inv[col[i]] = i;
    u128 x = (u128)C.k;
    for (int f = 0; f < 4; f++) {
        // relabel: block label = smallest position in block
        uint8_t mn[KMAX];
        for (int i = 0; i < KMAX; i++) mn[i] = 255;
        for (int p = 0; p < C.k; p++) {
            int q = inv[p];
            int b = C.lab[f][q];
            if (mn[b] == 255) mn[b] = (uint8_t)p;
            x = (x << 3) | mn[b];
        }
    }
    return x;
}

inline void search(Ctx& C, int* col, int ncell) {
    int k = C.k;
    if (ncell == k) {
        u128 code = leaf_code(C, col);
        std::array<uint8_t, KMAX> lam{};
        for (int i = 0; i < k; i++) lam[i] = (uint8_t)col[i];
        if (!C.have_best || code < C.best) {
            C.have_best = true;
            C.best = code;
            C.nbest = 1;
            if (C.keep_leaves) { C.leaves->clear(); C.leaves->push_back({C.g, lam}); }
        } else if (code == C.best) {
            C.nbest++;
            if (C.keep_leaves) C.leaves->push_back({C.g, lam});
        }
        return;
    }
    // first non-singleton cell
    int cnt[KMAX] = {0};
    for (int i = 0; i < k; i++) cnt[col[i]]++;
    int target = 0;
    while (cnt[target] == 1) target++;
    for (int v = 0; v < k; v++) {
        if (col[v] != target) continue;
        // twins are interchangeable by an automorphism: branch on one member per twin class
        bool dup = false;
        for (int u = 0; u < v && !dup; u++) if (col[u] == target && C.twin[u] == C.twin[v]) dup = true;
        if (dup) continue;
        int c2[KMAX];
        for (int i = 0; i < k; i++) c2[i] = 2 * col[i] + (col[i] == target && i != v ? 1 : 0);
        int n2 = refine(C, c2);
        search(C, c2, n2);
    }
}

}  // namespace canon_detail

// Shared state across the 4 form-permutations is handled by running all of them and keeping the global min.
inline CanonResult canonical(const Flat& F, bool keep_leaves = true) {
    using namespace canon_detail;
    CanonResult R;
    std::vector<std::pair<int, std::array<uint8_t, KMAX>>> all;
    bool have = false;
    u128 best = 0;
    int nbest = 0;
    for (int g = 0; g < 4; g++) {
        Ctx C;
        C.k = F.k;
        C.g = g;
        for (int f = 0; f < 4; f++) {
            for (int i = 0; i < F.k; i++) C.lab[f][i] = F.lab[FORMPERM[g][f]][i];
            for (int i = F.k; i < KMAX; i++) C.lab[f][i] = (uint8_t)i;
        }
        std::vector<std::pair<int, std::array<uint8_t, KMAX>>> lv;
        C.leaves = &lv;
        for (int i = 0; i < F.k; i++) {
            C.twin[i] = (uint8_t)i;
            for (int j = 0; j < i; j++) {
                bool same = true;
                for (int f = 0; f < 4; f++) same &= F.lab[f][i] == F.lab[f][j];
                if (same) { C.twin[i] = (uint8_t)j; break; }
            }
        }
        C.keep_leaves = keep_leaves;
        int col[KMAX] = {0};
        int n = refine(C, col);
        search(C, col, n);
        if (!have || C.best < best) {
            have = true;
            best = C.best;
            nbest = C.nbest;
            all = lv;
        } else if (C.best == best) {
            nbest += C.nbest;
            all.insert(all.end(), lv.begin(), lv.end());
        }
    }
    R.code = best;
    // |Aut| = (number of minimal leaves explored) x |twin-swap subgroup| (product of factorials of twin classes)
    {
        int cnt[KMAX] = {0};
        for (int i = 0; i < F.k; i++) {
            int t = i;
            for (int j = 0; j < i; j++) {
                bool same = true;
                for (int f = 0; f < 4; f++) same &= F.lab[f][i] == F.lab[f][j];
                if (same) { t = j; break; }
            }
            cnt[t]++;
        }
        for (int i = 0; i < F.k; i++) for (int c = 2; c <= cnt[i]; c++) nbest *= c;
    }
    R.naut = nbest;
    R.leaves = std::move(all);
    // decode canonical flat from code
    Flat G;
    G.init_free(F.k);
    u128 x = best;
    for (int f = 3; f >= 0; f--)
        for (int i = F.k - 1; i >= 0; i--) { G.lab[f][i] = (uint8_t)(x & 7); x >>= 3; }
    R.canon = G;
    return R;
}

inline i64 factorial(int n) { i64 r = 1; for (int i = 2; i <= n; i++) r *= i; return r; }
