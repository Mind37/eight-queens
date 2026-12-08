// C++ port of canon_flats.py, enumeration and weights only (no lattice-point counts).
//
// Classes of flats of the k-queens attack arrangement under S_k x <(x y),(d a)> (order 4 k!), generated rank by
// rank from upper covers; Möbius weights by the averaged Weisner formula
//   mu(F) = -(1/|M_F|) sum_{x lower cover} mu(x) (|M_F| - |M_x|),  c([x],F) = |[x]| u(x,[F]) / |[F]|.
// Checks: integrality of every c and mu; orbit sizes sum to the labelled flat count where known; multiplicativity of
// mu over connected components (using the tables for smaller k from the same run).
//
// A flat is handled through a basis of the flat itself, mod P = 2^31 - 1. Hyperplane (i,j,t) contains F iff the
// linear form l_t(queen i) - l_t(queen j) vanishes on the basis, so the four partitions are read off by grouping
// queens with equal value vectors. Ranks mod P equal ranks over Q (all minors have |det| <= 2^(2k) < P).
//
// Usage: canon_flats_cpp <kmax> [threads] [dump]   (dump: write class table for kmax to classes_q<kmax>.tsv)
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <sys/resource.h>
#include <thread>
#include <unordered_map>
#include <vector>

typedef unsigned __int128 u128;
typedef __int128 i128;
static const uint64_t P = 2147483647ULL;
static const int FM[4][4] = {{0, 1, 2, 3}, {1, 0, 2, 3}, {0, 1, 3, 2}, {1, 0, 3, 2}};

struct H128 {
    size_t operator()(const u128& v) const {
        uint64_t a = (uint64_t)v, b = (uint64_t)(v >> 64);
        return (size_t)(a * 0x9E3779B97F4A7C15ULL ^ (b + 0x7F4A7C159E3779B9ULL + (a << 6) + (a >> 2)));
    }
};

typedef std::array<std::array<uint8_t, 8>, 4> Parts;

static int K;      // number of queens
static int NV;     // 2K
static int NH;     // 4 * C(K,2)
static std::vector<std::array<int, 3>> HYP;  // (i, j, t)

static uint64_t mulm(uint64_t a, uint64_t b) { return (a * b) % P; }
static uint64_t powm(uint64_t a, uint64_t e) {
    uint64_t r = 1;
    while (e) { if (e & 1) r = mulm(r, a); a = mulm(a, a); e >>= 1; }
    return r;
}

// linear form of family t at queen i, evaluated on vector v (length NV): x_i = v[i], y_i = v[K+i]
static inline uint64_t lform(int t, int i, const uint64_t* v) {
    uint64_t x = v[i], y = v[K + i];
    switch (t) {
        case 0: return x;
        case 1: return y;
        case 2: return (x + P - y) % P;
        default: return (x + y) % P;
    }
}

struct Basis {  // basis of the flat itself
    int d = 0;
    uint64_t b[16][16];
};

static void full_basis(Basis& B) {
    B.d = NV;
    for (int r = 0; r < NV; r++)
        for (int c = 0; c < NV; c++) B.b[r][c] = (r == c);
}

static uint64_t hval(int h, const uint64_t* v) {
    int i = HYP[h][0], j = HYP[h][1], t = HYP[h][2];
    return (lform(t, i, v) + P - lform(t, j, v)) % P;
}

// intersect with hyperplane h; returns false if h already contains the flat
static bool cut(Basis& B, int h) {
    uint64_t phi[16];
    int p = -1;
    for (int r = 0; r < B.d; r++) {
        phi[r] = hval(h, B.b[r]);
        if (phi[r] && p < 0) p = r;
    }
    if (p < 0) return false;
    uint64_t inv = powm(phi[p], P - 2);
    Basis N;
    N.d = 0;
    for (int r = 0; r < B.d; r++) {
        if (r == p) continue;
        uint64_t f = mulm(phi[r], inv);
        for (int c = 0; c < NV; c++) N.b[N.d][c] = (B.b[r][c] + P - mulm(f, B.b[p][c])) % P;
        N.d++;
    }
    B = N;
    return true;
}

static void parts_of_basis(const Basis& B, Parts& out) {
    for (int t = 0; t < 4; t++) {
        uint64_t val[8][16];
        for (int i = 0; i < K; i++)
            for (int r = 0; r < B.d; r++) val[i][r] = lform(t, i, B.b[r]);
        int nb = 0;
        int lab[8];
        for (int i = 0; i < K; i++) {
            lab[i] = -1;
            for (int j = 0; j < i; j++)
                if (memcmp(val[i], val[j], sizeof(uint64_t) * B.d) == 0) { lab[i] = lab[j]; break; }
            if (lab[i] < 0) lab[i] = nb++;
        }
        for (int i = 0; i < K; i++) out[t][i] = (uint8_t)lab[i];
    }
}

static u128 mask_of_parts(const Parts& p) {
    u128 m = 0;
    for (int h = 0; h < NH; h++)
        if (p[HYP[h][2]][HYP[h][0]] == p[HYP[h][2]][HYP[h][1]]) m |= (u128)1 << h;
    return m;
}

static int popc(u128 m) { return __builtin_popcountll((uint64_t)m) + __builtin_popcountll((uint64_t)(m >> 64)); }

static void basis_of_parts(const Parts& p, Basis& B) {
    full_basis(B);
    for (int h = 0; h < NH; h++)
        if (p[HYP[h][2]][HYP[h][0]] == p[HYP[h][2]][HYP[h][1]]) cut(B, h);
}

// ---------------- canonical form ----------------

static void refine(const Parts& q, int k, int* col) {
    int sz[4][8];
    for (int t = 0; t < 4; t++) {
        for (int b = 0; b < 8; b++) sz[t][b] = 0;
        for (int i = 0; i < k; i++) sz[t][q[t][i]]++;
    }
    u128 sig[8];
    for (int i = 0; i < k; i++) {
        u128 s = 0;
        for (int t = 0; t < 4; t++) s = s * 16 + sz[t][q[t][i]];
        sig[i] = s;
    }
    auto rankit = [&](u128* s) {
        u128 u[8];
        for (int i = 0; i < k; i++) u[i] = s[i];
        std::sort(u, u + k);
        int n = std::unique(u, u + k) - u;
        for (int i = 0; i < k; i++) col[i] = std::lower_bound(u, u + n, s[i]) - u;
        return n;
    };
    int ncol = rankit(sig);
    while (true) {
        for (int i = 0; i < k; i++) {
            u128 s = col[i];
            for (int t = 0; t < 4; t++) {
                int cnt[8] = {0};
                for (int j = 0; j < k; j++)
                    if (j != i && q[t][j] == q[t][i]) cnt[col[j]]++;
                for (int c = 0; c < 8; c++) s = s * 8 + cnt[c];
            }
            sig[i] = s;
        }
        int n2 = rankit(sig);
        if (n2 == ncol) return;
        ncol = n2;
    }
}

struct CanonOut { u128 code; uint32_t stab; };

static CanonOut canon(const Parts& parts, int k) {
    CanonOut best{0, 0};
    bool have = false;
    for (int f = 0; f < 4; f++) {
        Parts q;
        for (int t = 0; t < 4; t++) q[FM[f][t]] = parts[t];
        int col[8];
        refine(q, k, col);
        int ord[8];
        for (int i = 0; i < k; i++) ord[i] = i;
        std::stable_sort(ord, ord + k, [&](int a, int b) { return col[a] < col[b]; });
        // cells: [start, end)
        int cs[9], nc = 0;
        for (int i = 0; i < k; i++)
            if (i == 0 || col[ord[i]] != col[ord[i - 1]]) cs[nc++] = i;
        cs[nc] = k;
        // enumerate permutations within cells (odometer of next_permutation)
        int seq[8];
        for (int i = 0; i < k; i++) seq[i] = ord[i];
        for (int c = 0; c < nc; c++) std::sort(seq + cs[c], seq + cs[c + 1]);
        while (true) {
            u128 code = 0;
            for (int t = 0; t < 4; t++) {
                int map[8];
                for (int b = 0; b < 8; b++) map[b] = -1;
                int nb = 0;
                for (int i = 0; i < k; i++) {
                    int b = q[t][seq[i]];
                    if (map[b] < 0) map[b] = nb++;
                    code = code * 8 + map[b];
                }
            }
            if (!have || code < best.code) { best.code = code; best.stab = 1; have = true; }
            else if (code == best.code) best.stab++;
            int c = nc - 1;
            while (c >= 0 && !std::next_permutation(seq + cs[c], seq + cs[c + 1])) c--;  // resets cell to sorted
            if (c < 0) break;
        }
    }
    return best;
}

static void parts_of_code(u128 code, int k, Parts& p) {
    for (int t = 3; t >= 0; t--)
        for (int i = k - 1; i >= 0; i--) { p[t][i] = (uint8_t)(code % 8); code /= 8; }
}

// ---------------- enumeration ----------------

struct Cls {
    u128 code;
    int rank;
    uint32_t stab;
    uint64_t orbit;
    int msize;
    i128 mu;
    std::vector<std::pair<uint32_t, uint32_t>> up;  // (class id, count)
};

static std::string i128s(i128 v) {
    if (v == 0) return "0";
    bool neg = v < 0;
    u128 u = neg ? (u128)(-v) : (u128)v;
    std::string s;
    while (u) { s += char('0' + (int)(u % 10)); u /= 10; }
    if (neg) s += '-';
    std::reverse(s.begin(), s.end());
    return s;
}

static double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
static double rss_gb() {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_maxrss / 1073741824.0;  // bytes on macOS
}

static void setup(int k) {
    K = k; NV = 2 * k; HYP.clear();
    for (int i = 0; i < k; i++)
        for (int j = i + 1; j < k; j++)
            for (int t = 0; t < 4; t++) HYP.push_back({i, j, t});
    NH = (int)HYP.size();
}

static std::vector<std::pair<int, int>> components(const Parts& p, int k, std::vector<std::vector<int>>& comps) {
    int par[8];
    for (int i = 0; i < k; i++) par[i] = i;
    std::function<int(int)> find = [&](int a) { return par[a] == a ? a : par[a] = find(par[a]); };
    for (int t = 0; t < 4; t++)
        for (int i = 0; i < k; i++)
            for (int j = i + 1; j < k; j++)
                if (p[t][i] == p[t][j]) par[find(i)] = find(j);
    comps.clear();
    int idx[8];
    for (int i = 0; i < k; i++) idx[i] = -1;
    for (int i = 0; i < k; i++) {
        int r = find(i);
        if (idx[r] < 0) { idx[r] = comps.size(); comps.push_back({}); }
        comps[idx[r]].push_back(i);
    }
    return {};
}

#include <functional>

#ifndef NO_MAIN
int main(int argc, char** argv) {
    int kmax = argc > 1 ? atoi(argv[1]) : 6;
    int nth = argc > 2 ? atoi(argv[2]) : 4;
    bool dump = argc > 3 && std::string(argv[3]) == "dump";
    std::vector<std::unordered_map<u128, i128, H128>> tables(kmax + 1);
    bool ok_all = true;
    for (int k = 1; k <= kmax; k++) {
        setup(k);
        double t0 = now();
        uint64_t G = 4;
        for (int i = 2; i <= k; i++) G *= i;
        std::vector<Cls> cls;
        std::unordered_map<u128, uint32_t, H128> idx;
        Parts bot;
        for (int t = 0; t < 4; t++)
            for (int i = 0; i < 8; i++) bot[t][i] = (uint8_t)(i < k ? i : 0);
        CanonOut c0 = canon(bot, k);
        cls.push_back({c0.code, 0, c0.stab, G / c0.stab, 0, 1, {}});
        idx[c0.code] = 0;
        std::vector<std::vector<uint32_t>> levels(1, std::vector<uint32_t>{0});
        uint64_t ncov = 0;
        for (int r = 0; r < 2 * k - 2; r++) {
            const std::vector<uint32_t>& lev = levels[r];
            size_t n = lev.size();
            std::vector<std::vector<CanonOut>> res(n);
            std::atomic<size_t> next(0);
            std::atomic<uint64_t> cov(0);
            auto work = [&]() {
                size_t a;
                while ((a = next.fetch_add(1)) < n) {
                    const Cls& c = cls[lev[a]];
                    Parts p;
                    parts_of_code(c.code, k, p);
                    Basis B;
                    basis_of_parts(p, B);
                    u128 covered = mask_of_parts(p);
                    std::vector<CanonOut>& out = res[a];
                    for (int h = 0; h < NH; h++) {
                        if ((covered >> h) & 1) continue;
                        Basis N = B;
                        cut(N, h);
                        Parts cp;
                        for (int t = 0; t < 4; t++)
                            for (int i = 0; i < 8; i++) cp[t][i] = 0;
                        parts_of_basis(N, cp);
                        covered |= mask_of_parts(cp);
                        out.push_back(canon(cp, k));
                        cov++;
                    }
                }
            };
            std::vector<std::thread> th;
            for (int i = 0; i < nth; i++) th.emplace_back(work);
            for (auto& x : th) x.join();
            ncov += cov;
            std::vector<uint32_t> nxt;
            for (size_t a = 0; a < n; a++) {
                std::unordered_map<uint32_t, uint32_t> cnt;
                for (const CanonOut& co : res[a]) {
                    auto it = idx.find(co.code);
                    uint32_t id;
                    if (it == idx.end()) {
                        id = cls.size();
                        idx[co.code] = id;
                        cls.push_back({co.code, r + 1, co.stab, G / co.stab, 0, 0, {}});
                        nxt.push_back(id);
                    } else id = it->second;
                    cnt[id]++;
                }
                for (auto& kv : cnt) cls[lev[a]].up.push_back(kv);
            }
            levels.push_back(nxt);
            if (k >= 7)
                fprintf(stderr, "    k=%d rank %d: %zu classes, covers so far %llu, %.0fs, peak RSS %.2f GB\n", k, r + 1,
                        nxt.size(), (unsigned long long)ncov, now() - t0, rss_gb());
        }
        double tenum = now() - t0;
        // mu
        std::vector<std::vector<std::pair<uint32_t, uint32_t>>> lower(cls.size());
        uint64_t incid = 0;
        for (uint32_t x = 0; x < cls.size(); x++)
            for (auto& kv : cls[x].up) { lower[kv.first].push_back({x, kv.second}); incid++; }
        for (auto& c : cls) {
            Parts p;
            parts_of_code(c.code, k, p);
            c.msize = popc(mask_of_parts(p));
        }
        uint64_t bad = 0;
        for (size_t r = 1; r < levels.size(); r++)
            for (uint32_t f : levels[r]) {
                Cls& F = cls[f];
                i128 s = 0;
                for (auto& xu : lower[f]) {
                    const Cls& x = cls[xu.first];
                    u128 num = (u128)x.orbit * xu.second;
                    if (num % F.orbit) bad++;
                    i128 cnt = (i128)(num / F.orbit);
                    s += cnt * x.mu * (F.msize - x.msize);
                }
                if (s % F.msize) bad++;
                F.mu = -s / F.msize;
            }
        u128 orbsum = 0;
        for (auto& c : cls) orbsum += c.orbit;
        // multiplicativity
        uint64_t nconn = 0, mbad = 0;
        std::vector<std::vector<int>> comps;
        for (auto& c : cls) {
            Parts p;
            parts_of_code(c.code, k, p);
            components(p, k, comps);
            if (comps.size() == 1) { nconn++; continue; }
            i128 prod = 1;
            for (auto& cm : comps) {
                Parts sp;
                for (int t = 0; t < 4; t++) {
                    for (int i = 0; i < 8; i++) sp[t][i] = 0;
                    for (size_t i = 0; i < cm.size(); i++) sp[t][i] = p[t][cm[i]];
                    // relabel blocks to 0.. so that labels stay < 8
                    int map[8];
                    for (int b = 0; b < 8; b++) map[b] = -1;
                    int nb = 0;
                    for (size_t i = 0; i < cm.size(); i++) {
                        int b = sp[t][i];
                        if (map[b] < 0) map[b] = nb++;
                        sp[t][i] = map[b];
                    }
                }
                int j = cm.size();
                setup(j);
                CanonOut sc = canon(sp, j);
                setup(k);
                auto it = tables[j].find(sc.code);
                if (it == tables[j].end()) { mbad++; prod = 0; break; }
                prod *= it->second;
            }
            if (prod != c.mu) mbad++;
        }
        for (auto& c : cls) tables[k][c.code] = c.mu;
        i128 mutop = cls[levels.back()[0]].mu;
        printf("k=%d: classes per rank [", k);
        for (size_t r = 0; r < levels.size(); r++) printf("%s%zu", r ? ", " : "", levels[r].size());
        printf("], total %zu, connected %llu\n", cls.size(), (unsigned long long)nconn);
        printf("  cover computations %llu, class incidences %llu, labelled flats (orbit sum) %s\n",
               (unsigned long long)ncov, (unsigned long long)incid, i128s((i128)orbsum).c_str());
        printf("  integrality failures %llu, multiplicativity failures %llu, mu(top) %s\n", (unsigned long long)bad,
               (unsigned long long)mbad, i128s(mutop).c_str());
        printf("  time: enumerate %.1fs, total %.1fs, peak RSS %.2f GB\n", tenum, now() - t0, rss_gb());
        fflush(stdout);
        if (bad || mbad) ok_all = false;
        if (dump && k == kmax) {
            char fn[64];
            snprintf(fn, sizeof fn, "classes_q%d.tsv", k);
            FILE* f = fopen(fn, "w");
            fprintf(f, "# id\trank\torbit\tmu\tconnected\tparts(x;y;d;a)\n");
            for (size_t i = 0; i < cls.size(); i++) {
                Parts p;
                parts_of_code(cls[i].code, k, p);
                components(p, k, comps);
                fprintf(f, "%zu\t%d\t%llu\t%s\t%d\t", i, cls[i].rank, (unsigned long long)cls[i].orbit,
                        i128s(cls[i].mu).c_str(), comps.size() == 1 ? 1 : 0);
                for (int t = 0; t < 4; t++) {
                    for (int j = 0; j < k; j++) fprintf(f, "%d", p[t][j]);
                    fprintf(f, t < 3 ? ";" : "\n");
                }
            }
            fclose(f);
        }
    }
    printf(ok_all ? "ALL CHECKS PASSED\n" : "SOME CHECK FAILED\n");
    return ok_all ? 0 : 1;
}
#endif
