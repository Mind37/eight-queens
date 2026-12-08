// Accumulate  Σ_{connected classes [F] on k queens} |[F]| μ(F) E_F(z)  exactly, grouped by denominator signature.
// Then Σ_{n>=1} C_k(n) x^n = x * (that sum)(x).
// Usage: ehrhart_all classes_file k threads out_file [start end]   (range over the heavy-first order)
// Output lines:  sig h1,h2,...   (empty sig written as "-")
//                num c0 c1 ...   (decimal integers)
#include <atomic>
#include <chrono>
#include <mutex>
#include <thread>
#include "ehrhart.hpp"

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

struct Acc {
    std::map<std::vector<int>, std::vector<i128>> terms;
    void add(const EhrhartSeries& E, i128 w) {
        for (auto& kv : E.terms) {
            auto& v = terms[kv.first];
            if (v.size() < kv.second.size()) v.resize(kv.second.size(), 0);
            for (size_t h = 0; h < kv.second.size(); h++) {
                i128 p;
                if (__builtin_mul_overflow((i128)kv.second[h], w, &p) || __builtin_add_overflow(v[h], p, &v[h]))
                    die("accumulator overflow");
            }
        }
    }
    void merge(const Acc& o) {
        for (auto& kv : o.terms) {
            auto& v = terms[kv.first];
            if (v.size() < kv.second.size()) v.resize(kv.second.size(), 0);
            for (size_t h = 0; h < kv.second.size(); h++)
                if (__builtin_add_overflow(v[h], kv.second[h], &v[h])) die("accumulator overflow");
        }
    }
};

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage: ehrhart_all classes_file k threads out_file [start end]\n"); return 1; }
    int k = atoi(argv[2]), nth = atoi(argv[3]);
    long long rstart = argc > 6 ? atoll(argv[5]) : 0, rend = argc > 6 ? atoll(argv[6]) : -1;
    struct Cls { Flat F; int naut, codim; long long mu; };
    std::vector<Cls> cls;
    {
        FILE* fp = fopen(argv[1], "r");
        if (!fp) die("cannot open classes file");
        char s[4][16];
        int na, cd;
        long long mu;
        while (fscanf(fp, "%15s %15s %15s %15s %d %d %lld", s[0], s[1], s[2], s[3], &na, &cd, &mu) == 7) {
            Flat F;
            F.init_free(k);
            for (int f = 0; f < 4; f++) for (int i = 0; i < k; i++) F.lab[f][i] = (uint8_t)(s[f][i] - '0');
            cls.push_back({F, na, cd, mu});
        }
        fclose(fp);
    }
    // heavy (high-dimensional) classes first for load balance
    std::vector<size_t> order(cls.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return cls[a].codim < cls[b].codim; });
    if (rend < 0 || rend > (long long)order.size()) rend = (long long)order.size();
    if (rstart > rend) rstart = rend;
    order = std::vector<size_t>(order.begin() + rstart, order.begin() + rend);
    std::vector<Acc> acc(nth);
    std::vector<EhrhartStats> tot(nth);
    std::vector<std::pair<int, std::string>> maxden(nth, {0, ""});
    std::atomic<size_t> next(0);
    std::mutex io;
    auto t0 = std::chrono::steady_clock::now();
    auto worker = [&](int tid) {
        for (;;) {
            size_t oi = next++;
            if (oi >= order.size()) break;
            const Cls& c = cls[order[oi]];
            if (c.mu == 0) continue;
            EhrhartResult R = ehrhart_of(c.F);
            i128 w = (i128)(4 * factorial(k) / c.naut) * c.mu;
            acc[tid].add(R.E, w);
            EhrhartStats& T = tot[tid];
            T.verts += R.st.verts; T.simplices += R.st.simplices; T.faces += R.st.faces; T.points += R.st.points;
            T.lp_calls += R.st.lp_calls;
            if (R.st.maxden > maxden[tid].first) maxden[tid] = {R.st.maxden, c.F.str()};
            if (oi % 1000 == 0) {
                std::lock_guard<std::mutex> g(io);
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                fprintf(stderr, "  %zu/%zu classes, %.0fs\n", oi, order.size(), el);
            }
        }
    };
    std::vector<std::thread> th;
    for (int t = 0; t < nth; t++) th.emplace_back(worker, t);
    for (auto& t : th) t.join();
    Acc all;
    EhrhartStats S;
    std::pair<int, std::string> md{0, ""};
    for (int t = 0; t < nth; t++) {
        all.merge(acc[t]);
        S.verts += tot[t].verts; S.simplices += tot[t].simplices; S.faces += tot[t].faces; S.points += tot[t].points;
        S.lp_calls += tot[t].lp_calls;
        if (maxden[t].first > md.first) md = maxden[t];
    }
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    FILE* fo = fopen(argv[4], "w");
    for (auto& kv : all.terms) {
        std::string sg;
        for (size_t i = 0; i < kv.first.size(); i++) sg += (i ? "," : "") + std::to_string(kv.first[i]);
        fprintf(fo, "sig %s\nnum", sg.empty() ? "-" : sg.c_str());
        for (auto& c : kv.second) fprintf(fo, " %s", i128s(c).c_str());
        fprintf(fo, "\n");
    }
    fclose(fo);
    printf("k=%d classes %zu (mu!=0 processed), vertices %lld, simplices %lld, open faces %lld, "
           "parallelepiped points %lld, LP calls %lld, max vertex denominator %d at %s, signatures %zu, %.1fs\n",
           k, cls.size(), S.verts, S.simplices, S.faces, S.points, S.lp_calls, md.first, md.second.c_str(),
           all.terms.size(), el);
    return 0;
}
