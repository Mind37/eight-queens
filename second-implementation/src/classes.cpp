// Generate classes of connected flats for k = 1..K and their Möbius values.
// Usage: classes K outdir [threads]
// Writes outdir/classes_k.txt with lines:  <x-labels> <y-labels> <d-labels> <a-labels> naut codim mu
#include <atomic>
#include <chrono>
#include <map>
#include <mutex>
#include <thread>
#include "mobius.hpp"

static double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static std::string labs(const Flat& F) {
    std::string s;
    for (int f = 0; f < 4; f++) {
        if (f) s += ' ';
        for (int i = 0; i < F.k; i++) s += char('0' + F.lab[f][i]);
    }
    return s;
}

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: classes K outdir [threads]\n"); return 1; }
    int K = atoi(argv[1]);
    std::string out = argv[2];
    int nth = argc > 3 ? atoi(argv[3]) : 1;
    std::vector<ClassRec> prev;
    {
        Flat F; F.init_free(1);
        prev.push_back({F, 4, 0});
    }
    MobiusTable T;
    // msum[j] = sum of mu over labelled connected flats on j queens = sum over classes of orbit * mu
    std::vector<i128> msum(K + 1, 0);
    msum[1] = 1;
    {
        FILE* fp = fopen((out + "/classes_1.txt").c_str(), "w");
        fprintf(fp, "%s 4 0 1\n", labs(prev[0].rep).c_str());
        fclose(fp);
    }
    for (int k = 2; k <= K; k++) {
        double t0 = now();
        // --- generation (parallel over parents)
        std::vector<std::vector<CanonResult>> perParent(prev.size());
        std::vector<GenStats> stats(nth);
        std::atomic<size_t> next(0);
        auto worker = [&](int tid) {
            for (;;) {
                size_t p = next++;
                if (p >= prev.size()) break;
                children(prev[p].rep, stats[tid], [&](const CanonResult& R) {
                    CanonResult c;
                    c.canon = R.canon; c.code = R.code; c.naut = R.naut;
                    perParent[p].push_back(c);
                });
            }
        };
        std::vector<std::thread> th;
        for (int t = 0; t < nth; t++) th.emplace_back(worker, t);
        for (auto& t : th) t.join();
        GenStats tot;
        for (auto& s : stats) {
            tot.candidates += s.candidates; tot.closed += s.closed;
            tot.canon_calls += s.canon_calls; tot.accepted += s.accepted;
        }
        std::vector<ClassRec> cur;
        std::unordered_set<u128, U128Hash> codes;
        for (auto& v : perParent)
            for (auto& c : v) {
                if (!codes.insert(c.code).second) die("duplicate class across parents (augmentation bug)");
                cur.push_back({c.canon, c.naut, c.canon.codim()});
            }
        double t1 = now();
        fprintf(stderr, "k=%d: %zu classes  (candidates %lld, closed %lld)  gen %.1fs\n", k, cur.size(),
                tot.candidates, tot.closed, t1 - t0);
        // --- Möbius, by increasing codimension
        std::sort(cur.begin(), cur.end(), [](const ClassRec& a, const ClassRec& b) {
            if (a.codim != b.codim) return a.codim < b.codim;
            return a.rep.key() < b.rep.key();
        });
        std::vector<i64> mu(cur.size());
        std::atomic<long long> ncov(0);
        size_t lo = 0;
        while (lo < cur.size()) {
            size_t hi = lo;
            while (hi < cur.size() && cur[hi].codim == cur[lo].codim) hi++;
            std::atomic<size_t> nx(lo);
            auto mw = [&]() {
                long long local = 0;
                for (;;) {
                    size_t i = nx++;
                    if (i >= hi) break;
                    double ta = now();
                    long long before = local;
                    bool top = cur[i].codim == 2 * k - 2;
                    // "point plus one": k-1 queens on one square, the other sharing exactly one form with it.
                    // chi_{A_F}(t) = chi_{A_{k-1}}(t) (t-(k-1)) t  =>  mu(F) = -(k-1) mu(top_{k-1})  (NOTES §3)
                    const Flat& Fr = cur[i].rep;
                    int ppo = -1;
                    for (int v = 0; v < k && ppo < 0; v++) {
                        bool restSame = true;
                        int r0 = v == 0 ? 1 : 0;
                        for (int f = 0; f < 4 && restSame; f++)
                            for (int u = 0; u < k; u++) if (u != v && Fr.lab[f][u] != Fr.lab[f][r0]) { restSame = false; break; }
                        if (!restSame) continue;
                        int shared = 0;
                        for (int f = 0; f < 4; f++) shared += Fr.lab[f][v] == Fr.lab[f][r0];
                        if (shared == 1) ppo = v;
                    }
                    i64 ppoMu = 0;
                    if (ppo >= 0) {
                        Flat P; P.init_free(k - 1);
                        for (int f = 0; f < 4; f++) for (int u = 0; u < k - 1; u++) P.lab[f][u] = 0;
                        ppoMu = -(i64)(k - 1) * (k - 1 == 1 ? 1 : T.mu.at(P.key()));
                    }
                    if (top && k > 6) mu[i] = 0;
                    else if (ppo >= 0 && k > 7) mu[i] = ppoMu;
                    else {
                        mu[i] = mobius_weisner(cur[i].rep, T, &local);
                        if (ppo >= 0) {
                            if (mu[i] != ppoMu) die("point-plus-one identity disagrees with Weisner");
                            fprintf(stderr, "  point-plus-one cross-check OK (k=%d): %lld\n", k, (long long)mu[i]);
                        }
                    }
                    double tb = now() - ta;
                    if (tb > 2.0)
                        fprintf(stderr, "  slow class codim %d %s: %.1fs, %lld covers\n", cur[i].codim,
                                cur[i].rep.str().c_str(), tb, local - before);
                }
                ncov += local;
            };
            std::vector<std::thread> th2;
            for (int t = 0; t < nth; t++) th2.emplace_back(mw);
            for (auto& t : th2) t.join();
            for (size_t i = lo; i < hi; i++) T.mu[cur[i].rep.key()] = mu[i];
            fprintf(stderr, "  codim %d: %zu classes done at %.1fs\n", cur[lo].codim, hi - lo, now() - t1);
            lo = hi;
        }
        // lattice top (all queens on one square): sum of mu over the whole lattice L(A_k) is 0 (k >= 2).
        // With T(n) = sum over set partitions of [n] of prod msum[|B|]: T(k) = 0 gives msum[k].
        {
            std::vector<i128> Tn(k + 1, 0);
            Tn[0] = 1;
            auto binom = [](int n, int r) { i128 b = 1; for (int i = 1; i <= r; i++) b = b * (n - r + i) / i; return b; };
            for (int n = 1; n < k; n++)
                for (int j = 1; j <= n; j++) Tn[n] += binom(n - 1, j - 1) * msum[j] * Tn[n - j];
            i128 mk = 0;
            for (int j = 1; j < k; j++) mk -= binom(k - 1, j - 1) * msum[j] * Tn[k - j];
            size_t topi = cur.size() - 1;
            if (cur[topi].codim != 2 * k - 2) die("top class not last");
            i128 others = 0;
            for (size_t i = 0; i < topi; i++) others += (i128)(4 * factorial(k) / cur[i].naut) * mu[i];
            i128 orb = 4 * factorial(k) / cur[topi].naut;
            if (orb != 1) die("top orbit != 1");
            i128 mtop = mk - others;
            if (k <= 6) {
                if (mtop != mu[topi]) die("top mu: sum identity disagrees with Weisner");
                fprintf(stderr, "  top mu cross-check (Weisner vs sum identity) OK: %lld\n", (long long)mu[topi]);
            }
            mu[topi] = (i64)mtop;
            T.mu[cur[topi].rep.key()] = mu[topi];
            msum[k] = mk;
        }
        double t2 = now();
        fprintf(stderr, "k=%d: mobius %.1fs, lower covers enumerated %lld\n", k, t2 - t1, ncov.load());
        FILE* fp = fopen((out + "/classes_" + std::to_string(k) + ".txt").c_str(), "w");
        for (size_t i = 0; i < cur.size(); i++)
            fprintf(fp, "%s %d %d %lld\n", labs(cur[i].rep).c_str(), cur[i].naut, cur[i].codim, (long long)mu[i]);
        fclose(fp);
        prev = std::move(cur);
    }
    return 0;
}
