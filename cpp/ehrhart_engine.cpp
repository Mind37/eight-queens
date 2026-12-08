// Exact Ehrhart engine, C++ port of ehrhart.py, our own code.
//
// Input: a class table from `canon_flats_cpp <k> <threads> dump` (classes_q<k>.tsv). For every connected class F,
// queens sharing a square are collapsed and the collapsed flat is canonicalised, so each distinct polytope
// Q = F ∩ [0,1]^N is computed once, with weight W = Σ |[F]| μ(F) over the classes that reduce to it.
// Output: Σ_F |[F]| μ(F) E_F(z), as exact numerators grouped by denominator Π(1 - z^m) (the z shift for the board
// size is applied by the assembly step, not here).
//
// Per polytope (all exact, integers):
//   1. lattice basis K of F ∩ Z^N (unimodular column operations), cone C = {(λ,t) : 0 <= Kλ <= t};
//   2. extreme rays of C by double description; ray (λ,t) primitive, t = vertex denominator;
//   3. pulling triangulation (pull the lowest-index ray, recurse over facets, memoised by face);
//   4. half-open decomposition: facet i of a simplex excluded iff <n_i, y> < 0 for y = (sum of rays) perturbed
//      lexicographically (proof: the half-open decomposition lemma of the paper);
//   5. fundamental parallelepiped of each half-open simplicial cone enumerated through the Hermite normal form box,
//      coefficients tracked incrementally mod |det|; degree histogram per simplex.
//
// Usage: ehrhart_engine <classes.tsv> <threads> <out.txt> [maxdim] [sample_per_dim seed]
//   sample mode (timing, stage 3): only `sample_per_dim` random distinct polytopes per dimension, no output sums.
#define NO_MAIN
#include "canon_flats.cpp"

#include <bitset>
#include <fstream>
#include <map>
#include <mutex>
#include <random>
#include <set>
#include <unordered_set>
#include <sstream>

typedef int64_t i64;

// Variant settings (the rerun with different choices, Section 9 of the paper). Defaults reproduce the original run exactly.
//   EH_PULL=high   pull the highest-numbered ray first (a different pulling triangulation)
//   EH_YSEED=<n>   generic point = random positive combination of the rays (seed n), tie-break order reversed
static bool g_pull_high = false;
static uint64_t g_yseed = 0;

static i128 gcd128(i128 a, i128 b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { i128 t = a % b; a = b; b = t; }
    return a;
}

static void die(const char* msg) {
    fprintf(stderr, "FATAL: %s\n", msg);
    exit(2);
}

// ---------------- integer kernel ----------------
// Z-basis of {z in Z^N : A z = 0}: returns vectors of length N.
static std::vector<std::vector<i64>> int_kernel(std::vector<std::vector<i64>> m, int N) {
    std::vector<std::vector<i64>> U(N, std::vector<i64>(N, 0));
    for (int i = 0; i < N; i++) U[i][i] = 1;
    int c = 0;
    for (size_t r = 0; r < m.size() && c < N; r++) {
        while (true) {
            int j0 = -1;
            for (int j = c; j < N; j++)
                if (m[r][j] != 0 && (j0 < 0 || llabs(m[r][j]) < llabs(m[r][j0]))) j0 = j;
            if (j0 < 0) break;
            if (j0 != c) {
                for (auto& row : m) std::swap(row[c], row[j0]);
                for (auto& row : U) std::swap(row[c], row[j0]);
            }
            bool done = true;
            for (int j = c + 1; j < N; j++) {
                if (m[r][j]) {
                    i64 q = m[r][j] / m[r][c];
                    for (auto& row : m) row[j] -= q * row[c];
                    for (auto& row : U) row[j] -= q * row[c];
                    if (m[r][j]) done = false;
                }
            }
            if (done) { c++; break; }
        }
    }
    std::vector<std::vector<i64>> K;
    for (int j = c; j < N; j++) {
        std::vector<i64> v(N);
        for (int i = 0; i < N; i++) v[i] = U[i][j];
        K.push_back(v);
    }
    return K;
}

// exact rank of integer vectors (fraction-free elimination with gcd reduction)
static int rank_vecs(const std::vector<const i64*>& vs, int D) {
    std::vector<std::array<i128, 16>> rows;
    rows.reserve(vs.size());
    for (auto v : vs) {
        std::array<i128, 16> a{};
        for (int i = 0; i < D; i++) a[i] = v[i];
        rows.push_back(a);
    }
    int r = 0;
    int n = rows.size();
    for (int col = 0; col < D && r < n; col++) {
        int p = -1;
        for (int i = r; i < n; i++)
            if (rows[i][col] != 0) { p = i; break; }
        if (p < 0) continue;
        std::swap(rows[r], rows[p]);
        for (int i = r + 1; i < n; i++) {
            if (rows[i][col] == 0) continue;
            i128 a = rows[r][col], b = rows[i][col];
            i128 g = 0;
            for (int j = 0; j < D; j++) {
                rows[i][j] = a * rows[i][j] - b * rows[r][j];
                g = gcd128(g, rows[i][j]);
            }
            if (g > 1)
                for (int j = 0; j < D; j++) rows[i][j] /= g;
        }
        r++;
    }
    return r;
}

// ---------------- the polytope ----------------
struct Poly {
    int N = 0, d = 0, D = 0;
    std::vector<std::vector<i64>> rows;  // 2N rows of length D: (K_i,0) and (-K_i,1)
};

static Poly make_poly(const Parts& p, int k) {
    int xb[8], yb[8];
    int bx = 0, by = 0;
    int xi[8], yi[8];
    for (int i = 0; i < k; i++) {
        int a = -1;
        for (int j = 0; j < bx; j++) if (xb[j] == p[0][i]) a = j;
        if (a < 0) { xb[bx] = p[0][i]; a = bx++; }
        xi[i] = a;
        int b = -1;
        for (int j = 0; j < by; j++) if (yb[j] == p[1][i]) b = j;
        if (b < 0) { yb[by] = p[1][i]; b = by++; }
        yi[i] = b;
    }
    int N = bx + by;
    std::vector<std::vector<i64>> A;
    for (int fam = 2; fam <= 3; fam++) {
        int sgn = fam == 2 ? -1 : 1;
        for (int i = 0; i < k; i++) {
            // link queen i to the next queen in its block
            for (int j = i + 1; j < k; j++) {
                if (p[fam][j] != p[fam][i]) continue;
                std::vector<i64> row(N, 0);
                row[xi[i]] += 1; row[bx + yi[i]] += sgn;
                row[xi[j]] -= 1; row[bx + yi[j]] -= sgn;
                bool nz = false;
                for (auto x : row) if (x) nz = true;
                if (nz) A.push_back(row);
                break;
            }
        }
    }
    auto K = int_kernel(A, N);
    Poly P;
    P.N = N; P.d = K.size(); P.D = P.d + 1;
    for (int i = 0; i < N; i++) {
        std::vector<i64> r(P.D, 0);
        for (int j = 0; j < P.d; j++) r[j] = K[j][i];
        P.rows.push_back(r);
    }
    for (int i = 0; i < N; i++) {
        std::vector<i64> r(P.D, 0);
        for (int j = 0; j < P.d; j++) r[j] = -K[j][i];
        r[P.d] = 1;
        P.rows.push_back(r);
    }
    return P;
}

// ---------------- double description ----------------
struct Rays {
    std::vector<std::array<i64, 16>> v;
    std::vector<uint64_t> tight;
};

static i128 dotr(const std::vector<i64>& a, const std::array<i64, 16>& y, int D) {
    i128 s = 0;
    for (int i = 0; i < D; i++) s += (i128)a[i] * y[i];
    return s;
}

static void make_primitive(std::array<i128, 16>& w, int D, std::array<i64, 16>& out) {
    i128 g = 0;
    for (int i = 0; i < D; i++) g = gcd128(g, w[i]);
    for (int i = 0; i < D; i++) {
        i128 x = w[i] / g;
        if (x > INT64_MAX / 4 || x < -INT64_MAX / 4) die("ray entry overflow");
        out[i] = (i64)x;
    }
}

static Rays extreme_rays(const Poly& P) {
    int D = P.D, nr = P.rows.size();
    std::vector<int> init;
    for (int i = 0; i < nr && (int)init.size() < D; i++) {
        std::vector<const i64*> vs;
        for (int j : init) vs.push_back(P.rows[j].data());
        vs.push_back(P.rows[i].data());
        if (rank_vecs(vs, D) > (int)init.size()) init.push_back(i);
    }
    if ((int)init.size() < D) die("cone not pointed");
    // initial rays: columns of adj(A0) with sign so that A0 r = |det| e_j (Bareiss on [A0 | I])
    std::vector<std::array<i128, 32>> M(D);
    for (int i = 0; i < D; i++) {
        for (int j = 0; j < D; j++) M[i][j] = P.rows[init[i]][j];
        for (int j = 0; j < D; j++) M[i][D + j] = (i == j);
    }
    // Gauss-Jordan over rationals via fraction-free steps with gcd row reduction
    for (int c = 0; c < D; c++) {
        int p = -1;
        for (int i = c; i < D; i++) if (M[i][c] != 0) { p = i; break; }
        std::swap(M[c], M[p]);
        for (int i = 0; i < D; i++) {
            if (i == c || M[i][c] == 0) continue;
            i128 a = M[c][c], b = M[i][c];
            i128 g = 0;
            for (int j = 0; j < 2 * D; j++) { M[i][j] = a * M[i][j] - b * M[c][j]; g = gcd128(g, M[i][j]); }
            if (g > 1) for (int j = 0; j < 2 * D; j++) M[i][j] /= g;
        }
    }
    // now row i: M[i][i] * x_i = (row of inverse scaled); inverse column j = (M[i][D+j] / M[i][i])_i
    Rays R;
    for (int j = 0; j < D; j++) {
        // ray = column j of the inverse: x_i = M[i][D+j] / M[i][i], scaled by the lcm of the reduced denominators
        i128 nums[16], dens[16], L = 1;
        for (int i = 0; i < D; i++) {
            i128 nu = M[i][D + j], de = M[i][i];
            if (de < 0) { de = -de; nu = -nu; }
            i128 g = gcd128(nu, de);
            if (g == 0) g = de;
            nums[i] = nu / g; dens[i] = de / g;
            L = L / gcd128(L, dens[i]) * dens[i];
        }
        std::array<i128, 16> w{};
        for (int i = 0; i < D; i++) w[i] = nums[i] * (L / dens[i]);
        std::array<i64, 16> r{};
        make_primitive(w, D, r);
        R.v.push_back(r);
    }
    for (auto& r : R.v) {
        uint64_t m = 0;
        for (int i : init) if (dotr(P.rows[i], r, D) == 0) m |= 1ULL << i;
        R.tight.push_back(m);
    }
    std::vector<bool> done(nr, false);
    for (int i : init) done[i] = true;
    for (int a = 0; a < nr; a++) {
        if (done[a]) continue;
        size_t n = R.v.size();
        std::vector<i128> val(n);
        std::vector<int> pos, neg, zer;
        for (size_t i = 0; i < n; i++) {
            val[i] = dotr(P.rows[a], R.v[i], D);
            if (val[i] > 0) pos.push_back(i); else if (val[i] < 0) neg.push_back(i); else zer.push_back(i);
        }
        Rays NR;
        for (int i : pos) { NR.v.push_back(R.v[i]); NR.tight.push_back(R.tight[i]); }
        for (int i : zer) { NR.v.push_back(R.v[i]); NR.tight.push_back(R.tight[i] | (1ULL << a)); }
        for (int p : pos)
            for (int q : neg) {
                uint64_t common = R.tight[p] & R.tight[q];
                if (__builtin_popcountll(common) < D - 2) continue;
                bool adj = true;
                for (size_t u = 0; u < n && adj; u++)
                    if ((int)u != p && (int)u != q && (R.tight[u] & common) == common) adj = false;
                if (!adj) continue;
                std::array<i128, 16> w{};
                for (int i = 0; i < D; i++) w[i] = val[p] * R.v[q][i] - val[q] * R.v[p][i];
                std::array<i64, 16> r{};
                make_primitive(w, D, r);
                NR.v.push_back(r);
                NR.tight.push_back(common | (1ULL << a));
            }
        R = NR;
        done[a] = true;
    }
    for (size_t i = 0; i < R.v.size(); i++) {
        uint64_t m = 0;
        for (int a = 0; a < nr; a++) if (dotr(P.rows[a], R.v[i], D) == 0) m |= 1ULL << a;
        R.tight[i] = m;
        if (R.v[i][D - 1] <= 0) die("ray with t <= 0");
    }
    if (R.v.size() > 1024) die("more than 1024 rays");
    return R;
}

// ---------------- pulling triangulation ----------------
struct Face {  // subset of rays (at most 1024)
    uint64_t w[16] = {0};
    void set(size_t i) { w[i >> 6] |= 1ULL << (i & 63); }
    bool test(size_t i) const { return (w[i >> 6] >> (i & 63)) & 1; }
    size_t count() const { size_t c = 0; for (int i = 0; i < 16; i++) c += __builtin_popcountll(w[i]); return c; }
    bool none() const { for (int i = 0; i < 16; i++) if (w[i]) return false; return true; }
    size_t next(size_t i) const {  // first set index >= i, or 1024
        if (i >= 1024) return 1024;
        size_t b = i >> 6;
        uint64_t m = w[b] & (~0ULL << (i & 63));
        while (true) {
            if (m) return (b << 6) + __builtin_ctzll(m);
            if (++b >= 16) return 1024;
            m = w[b];
        }
    }
    size_t first() const { return next(0); }
    size_t last() const {  // highest set index, or 1024
        for (int b = 15; b >= 0; b--) if (w[b]) return (size_t)(b << 6) + 63 - __builtin_clzll(w[b]);
        return 1024;
    }
    bool operator==(const Face& o) const { return memcmp(w, o.w, sizeof w) == 0; }
};
struct FaceHash {
    size_t operator()(const Face& f) const {
        uint64_t h = 1469598103934665603ULL;
        for (int i = 0; i < 16; i++) h = (h ^ f.w[i]) * 1099511628211ULL + (h >> 29);
        return (size_t)h;
    }
};

struct Triangulator {
    const Rays& R;
    int D, nrows;
    std::unordered_map<Face, int, FaceHash> rk;
    std::unordered_map<Face, std::vector<std::vector<uint16_t>>, FaceHash> memo;
    Triangulator(const Rays& r, int D_, int nr) : R(r), D(D_), nrows(nr) {}

    int rank_of(const Face& f) {
        auto it = rk.find(f);
        if (it != rk.end()) return it->second;
        std::vector<const i64*> vs;
        for (size_t i = f.first(); i < 1024; i = f.next(i + 1)) vs.push_back(R.v[i].data());
        int r = rank_vecs(vs, D);
        rk[f] = r;
        return r;
    }

    const std::vector<std::vector<uint16_t>>& tri(const Face& f) {
        auto it = memo.find(f);
        if (it != memo.end()) return it->second;
        std::vector<std::vector<uint16_t>> out;
        int rf = rank_of(f);
        size_t cnt = f.count();
        if ((int)cnt == rf) {
            std::vector<uint16_t> s;
            for (size_t i = f.first(); i < 1024; i = f.next(i + 1)) s.push_back(i);
            out.push_back(s);
        } else {
            size_t v = g_pull_high ? f.last() : f.first();
            uint64_t common = ~0ULL;
            for (size_t i = f.first(); i < 1024; i = f.next(i + 1)) common &= R.tight[i];
            std::unordered_set<Face, FaceHash> seen;
            std::vector<Face> facets;
            for (int a = 0; a < nrows; a++) {
                if ((common >> a) & 1) continue;
                Face S;
                for (size_t i = f.first(); i < 1024; i = f.next(i + 1))
                    if ((R.tight[i] >> a) & 1) S.set(i);
                if (S.none() || S.test(v)) continue;
                if (!seen.insert(S).second) continue;
                if (rank_of(S) == rf - 1) facets.push_back(S);
            }
            for (auto& S : facets) {
                const auto& sub = tri(S);
                for (auto s : sub) {
                    s.push_back(v);
                    std::sort(s.begin(), s.end());
                    out.push_back(s);
                }
            }
        }
        auto res = memo.emplace(f, std::move(out));
        return res.first->second;
    }
};

// ---------------- simplicial cones ----------------
static int lex_sign(const i128* n, const i128* y0, int D) {
    i128 v = 0;
    for (int i = 0; i < D; i++) v += n[i] * y0[i];
    if (v) return v > 0 ? 1 : -1;
    if (g_yseed) {
        for (int i = D - 1; i >= 0; i--) if (n[i]) return n[i] > 0 ? 1 : -1;
    } else {
        for (int i = 0; i < D; i++) if (n[i]) return n[i] > 0 ? 1 : -1;
    }
    die("zero normal");
    return 0;
}

struct Result {
    std::map<std::vector<int>, std::map<int, i128>> num;  // denominator multiset -> degree -> count
    double t_rays = 0, t_tri = 0, t_par = 0, t_acc = 0;
    uint64_t nsimp = 0, sumdet = 0, nrays = 0;
    int maxden = 0;
};

static void process_simplex(const Rays& R, const std::vector<uint16_t>& s, int D, const i128* y0, Result& res) {
    std::array<std::array<i128, 16>, 16> G{}, adj{};
    for (int r = 0; r < D; r++)
        for (int c = 0; c < D; c++) G[r][c] = R.v[s[c]][r];
    // adjugate via exact inverse: compute det and adj with a direct fraction-free Gauss-Jordan
    std::array<std::array<i128, 32>, 16> M;
    for (int i = 0; i < D; i++) {
        for (int j = 0; j < D; j++) M[i][j] = G[i][j];
        for (int j = 0; j < D; j++) M[i][D + j] = (i == j);
    }
    for (int c = 0; c < D; c++) {
        int p = -1;
        for (int i = c; i < D; i++) if (M[i][c] != 0) { p = i; break; }
        if (p < 0) die("singular simplex");
        std::swap(M[c], M[p]);
        for (int i = 0; i < D; i++) {
            if (i == c || M[i][c] == 0) continue;
            i128 a = M[c][c], b = M[i][c];
            i128 g = 0;
            for (int j = 0; j < 2 * D; j++) { M[i][j] = a * M[i][j] - b * M[c][j]; g = gcd128(g, M[i][j]); }
            if (g > 1) for (int j = 0; j < 2 * D; j++) M[i][j] /= g;
        }
    }
    // inverse entry (i, j) = M[i][D+j] / M[i][i]; |det| = lcm-free: compute det exactly by Bareiss separately
    i128 det;
    {
        std::array<std::array<i128, 16>, 16> B = G;
        int sign = 1;
        i128 prev = 1;
        for (int k = 0; k < D - 1; k++) {
            if (B[k][k] == 0) {
                int p = -1;
                for (int i = k + 1; i < D; i++) if (B[i][k] != 0) { p = i; break; }
                if (p < 0) die("singular simplex (det)");
                std::swap(B[k], B[p]);
                sign = -sign;
            }
            for (int i = k + 1; i < D; i++) {
                for (int j = k + 1; j < D; j++) B[i][j] = (B[i][j] * B[k][k] - B[i][k] * B[k][j]) / prev;
                B[i][k] = 0;
            }
            prev = B[k][k];
        }
        det = sign * B[D - 1][D - 1];
    }
    i128 adet = det < 0 ? -det : det;
    for (int i = 0; i < D; i++)
        for (int j = 0; j < D; j++) {
            i128 num = M[i][D + j] * det;
            if (num % M[i][i] != 0) die("adjugate not integral");
            adj[i][j] = num / M[i][i];  // adj = det * G^{-1}
        }
    int sgn = det > 0 ? 1 : -1;
    // inner normals n_i = sgn * adj row i ; exclusion flags
    bool excl[16];
    for (int i = 0; i < D; i++) {
        i128 n[16];
        for (int j = 0; j < D; j++) n[j] = sgn * adj[i][j];
        excl[i] = lex_sign(n, y0, D) < 0;
    }
    int degs[16];
    for (int i = 0; i < D; i++) degs[i] = (int)R.v[s[i]][D - 1];
    // HNF (lower triangular) of G by column operations -> box diagonal
    std::array<std::array<i128, 16>, 16> H = G;
    for (int i = 0; i < D; i++) {
        while (true) {
            int j0 = -1;
            for (int j = i; j < D; j++)
                if (H[i][j] != 0 && (j0 < 0 || (H[i][j] < 0 ? -H[i][j] : H[i][j]) < (H[i][j0] < 0 ? -H[i][j0] : H[i][j0]))) j0 = j;
            if (j0 < 0) die("HNF failed");
            if (j0 != i) for (int r = 0; r < D; r++) std::swap(H[r][i], H[r][j0]);
            bool done = true;
            for (int j = i + 1; j < D; j++) {
                if (H[i][j]) {
                    i128 q = H[i][j] / H[i][i];
                    for (int r = 0; r < D; r++) H[r][j] -= q * H[r][i];
                    if (H[i][j]) done = false;
                }
            }
            if (done) break;
        }
        if (H[i][i] < 0) for (int r = 0; r < D; r++) H[r][i] = -H[r][i];
    }
    i64 diag[16];
    i128 prod = 1;
    for (int i = 0; i < D; i++) { diag[i] = (i64)H[i][i]; prod *= H[i][i]; }
    if (prod != adet) die("HNF box size != |det|");
    // coefficient residues f = sgn * adj * x mod adet, tracked incrementally over the odometer x
    i64 A = (i64)adet;
    if (adet > ((i128)1 << 40)) die("det too large");
    i64 inc[16][16];  // inc[j][i] = sgn*adj[i][j] mod A  (effect of x_j += 1 on f_i)
    for (int j = 0; j < D; j++)
        for (int i = 0; i < D; i++) {
            i128 v = (sgn * adj[i][j]) % adet;
            if (v < 0) v += adet;
            inc[j][i] = (i64)v;
        }
    i64 f[16] = {0};
    i64 x[16] = {0};
    std::vector<int> dkey(degs, degs + D);
    std::sort(dkey.begin(), dkey.end());
    std::map<int, i128>& acc = res.num[dkey];
    std::vector<uint64_t> hist(1024, 0);
    int maxdeg = 0;
    for (uint64_t cnt = 0; cnt < (uint64_t)A; cnt++) {
        // degree of the current point
        i64 dn = 0;
        for (int i = 0; i < D; i++) {
            i64 fi = f[i];
            if (fi == 0 && excl[i]) fi = A;
            dn += fi * degs[i];
        }
        if (dn % A != 0) die("non-integral degree");
        int dg = (int)(dn / A);
        if (dg >= 1024) die("degree >= 1024");
        hist[dg]++;
        if (dg > maxdeg) maxdeg = dg;
        // advance odometer (last coordinate fastest)
        for (int j = D - 1; j >= 0; j--) {
            if (x[j] + 1 < diag[j]) {
                x[j]++;
                for (int i = 0; i < D; i++) { f[i] += inc[j][i]; if (f[i] >= A) f[i] -= A; }
                break;
            }
            // wrap x[j] from diag-1 to 0: subtract (diag-1)*inc
            for (int i = 0; i < D; i++) {
                i64 sub = (i64)(((i128)(diag[j] - 1) * inc[j][i]) % A);
                f[i] -= sub;
                if (f[i] < 0) f[i] += A;
            }
            x[j] = 0;
        }
    }
    for (int dg = 0; dg <= maxdeg; dg++)
        if (hist[dg]) acc[dg] += hist[dg];
    res.nsimp++;
    res.sumdet += (uint64_t)A;
}

static double nowd() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static void ehrhart_poly(const Parts& p, int k, Result& res, int& dim_out) {
    double t0 = nowd();
    Poly P = make_poly(p, k);
    dim_out = P.d;
    Rays R = extreme_rays(P);
    double t1 = nowd();
    Triangulator T(R, P.D, P.rows.size());
    Face all;
    for (size_t i = 0; i < R.v.size(); i++) all.set(i);
    const auto& simp = T.tri(all);
    double t2 = nowd();
    i128 y0[16] = {0};
    if (g_yseed) {
        std::mt19937_64 rng(g_yseed * 0x9E3779B97F4A7C15ULL + R.v.size());
        for (auto& r : R.v) {
            i128 w = 1 + (i128)(rng() % 1000003);
            for (int i = 0; i < P.D; i++) y0[i] += w * r[i];
        }
    } else {
        for (auto& r : R.v) for (int i = 0; i < P.D; i++) y0[i] += r[i];
    }
    for (auto& s : simp) process_simplex(R, s, P.D, y0, res);
    double t3 = nowd();
    res.t_rays += t1 - t0;
    res.t_tri += t2 - t1;
    res.t_par += t3 - t2;
    res.nrays += R.v.size();
    for (auto& r : R.v) res.maxden = std::max(res.maxden, (int)r[P.D - 1]);
}

// ---------------- driver ----------------
struct Distinct {
    Parts parts;
    int k;
    i128 weight = 0;
    int dim = 0;
};

static std::string s128(i128 v) { return i128s(v); }

int main(int argc, char** argv) {
    if (argc < 4) { fprintf(stderr, "usage: ehrhart_engine classes.tsv threads out.txt [maxdim] [sample seed]\n"); return 1; }
    std::string fn = argv[1];
    int nth = atoi(argv[2]);
    std::string outfn = argv[3];
    int maxdim = argc > 4 ? atoi(argv[4]) : 99;
    int sample = argc > 5 ? atoi(argv[5]) : 0;
    int seed = argc > 6 ? atoi(argv[6]) : 1;
    if (const char* e = getenv("EH_PULL")) g_pull_high = std::string(e) == "high";
    if (const char* e = getenv("EH_YSEED")) g_yseed = strtoull(e, nullptr, 10);
    fprintf(stderr, "settings: pull=%s, yseed=%llu\n", g_pull_high ? "high" : "low", (unsigned long long)g_yseed);
    double T0 = nowd();
    std::ifstream in(fn);
    std::string line;
    std::map<std::pair<int, u128>, size_t> index;
    std::vector<Distinct> dist;
    uint64_t nconn = 0;
    int k = 0;
    while (std::getline(in, line)) {
        if (line[0] == '#') continue;
        std::istringstream ss(line);
        std::string id, rank, orbit, mu, conn, parts;
        std::getline(ss, id, '\t'); std::getline(ss, rank, '\t'); std::getline(ss, orbit, '\t');
        std::getline(ss, mu, '\t'); std::getline(ss, conn, '\t'); std::getline(ss, parts, '\t');
        if (conn != "1") continue;
        nconn++;
        Parts p;
        for (auto& row : p) row.fill(0);
        int t = 0, i = 0;
        for (char c : parts) {
            if (c == ';') { t++; i = 0; continue; }
            p[t][i++] = c - '0';
        }
        k = i;
        i128 muv = 0;
        bool neg = false;
        for (char c : mu) { if (c == '-') neg = true; else muv = muv * 10 + (c - '0'); }
        if (neg) muv = -muv;
        i128 w = (i128)std::stoull(orbit) * muv;
        // collapse coincident queens
        std::vector<int> keep;
        for (int a = 0; a < k; a++) {
            bool dup = false;
            for (int b : keep) if (p[0][a] == p[0][b] && p[1][a] == p[1][b]) { dup = true; break; }
            if (!dup) keep.push_back(a);
        }
        int kk = keep.size();
        Parts sp;
        for (int tt = 0; tt < 4; tt++) {
            int map[8];
            for (int b = 0; b < 8; b++) map[b] = -1;
            int nb = 0;
            sp[tt].fill(0);
            for (int a = 0; a < kk; a++) {
                int bl = p[tt][keep[a]];
                if (map[bl] < 0) map[bl] = nb++;
                sp[tt][a] = map[bl];
            }
        }
        setup(kk);
        CanonOut co = canon(sp, kk);
        auto key = std::make_pair(kk, co.code);
        auto it = index.find(key);
        if (it == index.end()) {
            Distinct d;
            parts_of_code(co.code, kk, d.parts);
            d.k = kk;
            d.dim = 2 * k - atoi(rank.c_str());
            index[key] = dist.size();
            dist.push_back(d);
            it = index.find(key);
        }
        dist[it->second].weight += w;
    }
    fprintf(stderr, "k=%d: %llu connected classes -> %zu distinct polytopes (%.1fs)\n", k, (unsigned long long)nconn,
            dist.size(), nowd() - T0);
    std::vector<size_t> todo;
    for (size_t i = 0; i < dist.size(); i++)
        if (dist[i].dim <= maxdim && dist[i].weight != 0) todo.push_back(i);
    if (sample > 0) {
        std::map<int, std::vector<size_t>> bydim;
        for (size_t i : todo) bydim[dist[i].dim].push_back(i);
        std::mt19937_64 rng(seed);
        todo.clear();
        for (auto& kv : bydim) {
            auto v = kv.second;
            std::shuffle(v.begin(), v.end(), rng);
            for (int i = 0; i < sample && i < (int)v.size(); i++) todo.push_back(v[i]);
        }
    }
    // longest first for load balance
    std::sort(todo.begin(), todo.end(), [&](size_t a, size_t b) { return dist[a].dim > dist[b].dim; });
    std::atomic<size_t> next(0);
    std::vector<Result> tres(nth);
    std::map<int, std::array<double, 6>> perdim;  // dim -> count, time, simplices, sumdet, rays, maxden
    std::mutex mx;
    auto work = [&](int tid) {
        size_t a;
        while ((a = next.fetch_add(1)) < todo.size()) {
            Distinct& d = dist[todo[a]];
            Result r;
            int dim;
            double t0 = nowd();
            ehrhart_poly(d.parts, d.k, r, dim);
            double dt = nowd() - t0;
            if (dim != d.dim) die("dimension mismatch");
            double ta = nowd();
            Result& T = tres[tid];
            for (auto& kv : r.num) {
                auto& dst = T.num[kv.first];
                for (auto& e : kv.second) dst[e.first] += e.second * d.weight;
            }
            T.t_acc += nowd() - ta;
            T.t_rays += r.t_rays; T.t_tri += r.t_tri; T.t_par += r.t_par;
            T.nsimp += r.nsimp; T.sumdet += r.sumdet; T.nrays += r.nrays;
            T.maxden = std::max(T.maxden, r.maxden);
            std::lock_guard<std::mutex> g(mx);
            auto& pd = perdim[dim];
            pd[0] += 1; pd[1] += dt; pd[2] += r.nsimp; pd[3] += r.sumdet; pd[4] += r.nrays;
            pd[5] = std::max(pd[5], (double)r.maxden);
        }
    };
    std::vector<std::thread> th;
    for (int i = 0; i < nth; i++) th.emplace_back(work, i);
    for (auto& t : th) t.join();
    Result tot;
    for (auto& r : tres) {
        for (auto& kv : r.num) {
            auto& dst = tot.num[kv.first];
            for (auto& e : kv.second) dst[e.first] += e.second;
        }
        tot.t_rays += r.t_rays; tot.t_tri += r.t_tri; tot.t_par += r.t_par; tot.t_acc += r.t_acc;
        tot.nsimp += r.nsimp; tot.sumdet += r.sumdet; tot.maxden = std::max(tot.maxden, r.maxden);
    }
    printf("k=%d: %zu polytopes computed, %llu simplices, %llu parallelepiped points, max vertex denominator %d\n", k,
           todo.size(), (unsigned long long)tot.nsimp, (unsigned long long)tot.sumdet, tot.maxden);
    printf("  CPU seconds by phase: rays %.2f, triangulation %.2f, parallelepipeds %.2f, accumulation %.2f; wall %.1f s\n",
           tot.t_rays, tot.t_tri, tot.t_par, tot.t_acc, nowd() - T0);
    printf("  dim\tcount\tCPU s/poly\tsimplices/poly\tpoints/poly\trays/poly\tmax den\n");
    for (auto& kv : perdim) {
        auto& v = kv.second;
        printf("  %d\t%.0f\t%.4f\t%.0f\t%.0f\t%.0f\t%.0f\n", kv.first, v[0], v[1] / v[0], v[2] / v[0], v[3] / v[0],
               v[4] / v[0], v[5]);
    }
    if (sample == 0) {
        FILE* f = fopen(outfn.c_str(), "w");
        fprintf(f, "# k=%d  sum_F |[F]| mu(F) E_F(z), grouped by denominator prod(1 - z^m); line: m1,m2,..\\tdeg:coeff ...\n", k);
        for (auto& kv : tot.num) {
            bool any = false;
            for (auto& e : kv.second) if (e.second != 0) any = true;
            if (!any) continue;
            for (size_t i = 0; i < kv.first.size(); i++) fprintf(f, "%s%d", i ? "," : "", kv.first[i]);
            fprintf(f, "\t");
            bool first = true;
            for (auto& e : kv.second) {
                if (e.second == 0) continue;
                fprintf(f, "%s%d:%s", first ? "" : " ", e.first, s128(e.second).c_str());
                first = false;
            }
            fprintf(f, "\n");
        }
        fclose(f);
    }
    fflush(stdout);
    return 0;
}
