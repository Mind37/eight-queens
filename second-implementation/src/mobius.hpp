// Möbius function by Weisner's theorem with one fixed atom H per flat:
//   mu(F) = - sum { mu(G) : G a lower cover of F (G ⊋ F, dim G = dim F + 1), G ⊄ H }.
// Lower covers of F <-> rank-(r-1) flats (matroid hyperplanes) of the vector matroid on S_F = {pair hyperplanes ⊇ F}.
#pragma once
#include <unordered_map>
#include "core.hpp"
#include "gen.hpp"

struct Mask128 {
    uint64_t w[2] = {0, 0};
    void set(int i) { w[i >> 6] |= 1ull << (i & 63); }
    bool get(int i) const { return w[i >> 6] >> (i & 63) & 1; }
};

typedef std::array<i64, 2 * KMAX> Vec;

inline int rank_of(const std::vector<Vec>& W, const std::vector<int>& idx, int n) {
    Span S(n);
    for (int i : idx) S.add(W[i].data());
    return S.r;
}

inline bool is_zero(const Vec& v, int n) {
    for (int c = 0; c < n; c++) if (v[c]) return false;
    return true;
}

// Enumerate the rank-(R-1) flats (matroid hyperplanes) of a configuration of nonzero vectors, avoiding a set of
// forbidden vectors. Each hyperplane X is produced exactly once: in the branch of its first element w_t, where
// w_0..w_{t-1} become forbidden. A branch dies as soon as a forbidden vector falls into the span chosen so far
// (it projects to zero). Leaves report the top-level ids of a spanning set of X.
namespace hypenum {
static const int MAXE = 4 * 28 + 4;
struct Level {
    Vec W[MAXE]; int wid[MAXE]; int m;
    Vec Fb[MAXE]; int nf;
};
thread_local Level LV[2 * KMAX + 2];
thread_local int picked[2 * KMAX + 2];

inline bool project(const Vec& w, int p, Vec& v, int n) {  // v <- v mod w ; true if v becomes zero
    if (v[p] != 0) {
        i64 a = w[p], b = v[p];
        i64 g = gcd64(a, b);
        a /= g; b /= g;
        for (int c = 0; c < n; c++) {
            i64 x, y;
            if (__builtin_mul_overflow(v[c], a, &x) || __builtin_mul_overflow(w[c], b, &y)) die("project overflow");
            v[c] = x - y;
        }
        Span::normalize(v.data(), n);
    }
    for (int c = 0; c < n; c++) if (v[c]) return false;
    return true;
}

template <class Emit>
void rec(int depth, int R, int n, Emit& emit) {
    Level& L = LV[depth];
    int m = L.m;
    if (R == 1) { emit(picked, depth, (const int*)nullptr, 0); return; }
    // suffix ranks
    int rs[MAXE + 1];
    {
        Span S(n);
        rs[m] = 0;
        for (int t = m - 1; t >= 0; t--) { S.add(L.W[t].data()); rs[t] = S.r; }
    }
    if (rs[0] < R - 1) return;
    if (rs[0] == R - 1) {
        // the only candidate is span(W); it must avoid every forbidden vector
        Span S(n);
        for (int t = 0; t < m; t++) S.add(L.W[t].data());
        for (int f = 0; f < L.nf; f++) if (S.contains(L.Fb[f].data())) return;
        emit(picked, depth, L.wid, m);
        return;
    }
    Level& N = LV[depth + 1];
    for (int t = 0; t < m; t++) {
        if (rs[t] < R - 1) break;
        const Vec& w = L.W[t];
        int p = 0;
        while (w[p] == 0) p++;
        bool dead = false;
        N.nf = 0;
        for (int f = 0; f < L.nf && !dead; f++) {
            N.Fb[N.nf] = L.Fb[f];
            if (project(w, p, N.Fb[N.nf], n)) dead = true; else N.nf++;
        }
        for (int s = 0; s < t && !dead; s++) {
            N.Fb[N.nf] = L.W[s];
            if (project(w, p, N.Fb[N.nf], n)) dead = true; else N.nf++;
        }
        if (dead) continue;
        N.m = 0;
        for (int s = t + 1; s < m; s++) {
            N.W[N.m] = L.W[s];
            N.wid[N.m] = L.wid[s];
            if (!project(w, p, N.W[N.m], n)) N.m++;
        }
        picked[depth] = L.wid[t];
        rec(depth + 1, R - 1, n, emit);
    }
}
}  // namespace hypenum

// Hyperplanes of the matroid on vs (rank R) not containing vs[forbid] (or all, if forbid < 0).
// Each result is the full closed set, as indices into vs.
inline void matroid_hyperplanes(const std::vector<Vec>& vs, int R, int n, int forbid,
                                std::vector<std::vector<int>>& out) {
    using namespace hypenum;
    Level& L = LV[0];
    L.m = 0; L.nf = 0;
    for (int i = 0; i < (int)vs.size(); i++) {
        if (i == forbid) { L.Fb[L.nf++] = vs[i]; continue; }
        L.W[L.m] = vs[i]; L.wid[L.m] = i; L.m++;
    }
    auto emit = [&](const int* pk, int npk, const int* extra, int nextra) {
        Span S(n);
        for (int i = 0; i < npk; i++) S.add(vs[pk[i]].data());
        for (int i = 0; i < nextra; i++) S.add(vs[extra[i]].data());
        if (S.r != R - 1) die("hyperplane enumeration: wrong rank");
        std::vector<int> C;
        for (int i = 0; i < (int)vs.size(); i++) if (S.contains(vs[i].data())) C.push_back(i);
        out.push_back(std::move(C));
    };
    rec(0, R, n, emit);
}

struct HypRef { int f, i, j; };

inline void flat_hyperplanes(const Flat& F, std::vector<HypRef>& hs, std::vector<Vec>& vs) {
    for (int f = 0; f < 4; f++)
        for (int i = 0; i < F.k; i++)
            for (int j = i + 1; j < F.k; j++)
                if (F.same(f, i, j)) {
                    hs.push_back({f, i, j});
                    Vec v{};
                    form_vec(f, i, v.data(), 1);
                    form_vec(f, j, v.data(), -1);
                    vs.push_back(v);
                }
}

inline Flat flat_from_pairs(int k, const std::vector<HypRef>& hs, const std::vector<int>& idx) {
    Flat G;
    G.init_free(k);
    for (int x : idx) {
        const HypRef& h = hs[x];
        // union blocks of i and j in form f
        uint8_t a = G.lab[h.f][h.i], b = G.lab[h.f][h.j];
        if (a == b) continue;
        uint8_t lo = std::min(a, b), hi = std::max(a, b);
        for (int q = 0; q < k; q++) if (G.lab[h.f][q] == hi) G.lab[h.f][q] = lo;
    }
    return G;
}

struct MobiusTable {
    std::unordered_map<u128, i64, U128Hash> mu;  // canonical code of connected class -> mu
    bool has(u128 c) const { return mu.count(c) > 0; }
    i64 get_connected(const Flat& G) const {
        if (G.k == 1) return 1;
        CanonResult R = canonical(G, false);
        auto it = mu.find(R.code);
        if (it == mu.end()) die("mobius lookup: class not found");
        return it->second;
    }
    i64 get(const Flat& G) const {
        i64 r = 1;
        for (uint32_t comp : components(G)) {
            if (__builtin_popcount(comp) == 1) continue;
            i64 m = get_connected(restrict_to(G, comp));
            if (__builtin_mul_overflow(r, m, &r)) die("mu overflow");
        }
        return r;
    }
};

// Weisner with H = first hyperplane of S_F in (form, i, j) order.
inline i64 mobius_weisner(const Flat& F, const MobiusTable& T, long long* ncovers = nullptr) {
    std::vector<HypRef> hs;
    std::vector<Vec> vs;
    flat_hyperplanes(F, hs, vs);
    if (hs.empty()) return 1;
    int n = 2 * F.k;
    Span S(n);
    for (auto& v : vs) S.add(v.data());
    int r = S.r;
    std::vector<std::vector<int>> cov;
    matroid_hyperplanes(vs, r, n, 0, cov);
    if (ncovers) *ncovers += (long long)cov.size();
    i64 s = 0;
    for (auto& C : cov) {
        Flat G = flat_from_pairs(F.k, hs, C);
        i64 m = T.get(G);
        if (__builtin_add_overflow(s, m, &s)) die("mu sum overflow");
    }
    return -s;
}
