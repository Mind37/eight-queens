// Scale check (validation step 5): generate the k-queen children of a stride sample of (k-1)-queen classes and
// time the Ehrhart computation per dimension. Children of a sample of parents are an unbiased sample of all
// k-classes when the sample stride is uniform over parents (every class has exactly one parent).
// Usage: sample8 classes_{k-1}_file k stride [max_per_parent_dim] [threads]
#include <atomic>
#include <chrono>
#include <map>
#include <mutex>
#include <thread>
#include "ehrhart.hpp"

int main(int argc, char** argv) {
    if (argc < 4) { fprintf(stderr, "usage: sample8 parents_file k stride [threads]\n"); return 1; }
    int k = atoi(argv[2]);
    int stride = atoi(argv[3]);
    int nth = argc > 4 ? atoi(argv[4]) : 1;
    std::vector<Flat> parents;
    {
        FILE* fp = fopen(argv[1], "r");
        char s[4][16];
        int na, cd;
        long long mu;
        while (fscanf(fp, "%15s %15s %15s %15s %d %d %lld", s[0], s[1], s[2], s[3], &na, &cd, &mu) == 7) {
            Flat F;
            F.init_free(k - 1);
            for (int f = 0; f < 4; f++) for (int i = 0; i < k - 1; i++) F.lab[f][i] = (uint8_t)(s[f][i] - '0');
            parents.push_back(F);
        }
        fclose(fp);
    }
    std::vector<Flat> sample;
    GenStats gs;
    auto tg = std::chrono::steady_clock::now();
    for (size_t p = 0; p < parents.size(); p += stride)
        children(parents[p], gs, [&](const CanonResult& R) { sample.push_back(R.canon); });
    double tgen = std::chrono::duration<double>(std::chrono::steady_clock::now() - tg).count();
    size_t np = (parents.size() + stride - 1) / stride;
    printf("parents sampled %zu of %zu, children %zu -> estimated classes %.0f (gen %.1fs, %.2f ms/parent)\n", np,
           parents.size(), sample.size(), (double)sample.size() * parents.size() / np, tgen, 1000 * tgen / np);
    struct DimStat { long long n = 0, simp = 0, faces = 0, pts = 0, verts = 0; double sec = 0, maxsec = 0; int maxden = 0; };
    std::map<int, DimStat> st;
    std::mutex mx;
    std::atomic<size_t> next(0);
    auto worker = [&]() {
        for (;;) {
            size_t i = next++;
            if (i >= sample.size()) break;
            auto t0 = std::chrono::steady_clock::now();
            EhrhartResult R = ehrhart_of(sample[i]);
            double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::lock_guard<std::mutex> g(mx);
            DimStat& D = st[R.d];
            D.n++; D.simp += R.st.simplices; D.faces += R.st.faces; D.pts += R.st.points; D.verts += R.st.verts;
            D.sec += sec; D.maxsec = std::max(D.maxsec, sec); D.maxden = std::max(D.maxden, R.st.maxden);
        }
    };
    std::vector<std::thread> th;
    for (int t = 0; t < nth; t++) th.emplace_back(worker);
    for (auto& t : th) t.join();
    double tot = 0;
    for (auto& kv : st) {
        auto& D = kv.second;
        printf("dim %d: %lld polytopes, avg verts %.0f, avg simplices %.0f, avg faces %.0f, avg points %.0f, "
               "avg %.3fs, max %.2fs, maxden %d\n", kv.first, D.n, (double)D.verts / D.n, (double)D.simp / D.n,
               (double)D.faces / D.n, (double)D.pts / D.n, D.sec / D.n, D.maxsec, D.maxden);
        tot += D.sec;
    }
    printf("sample thread-seconds %.1f -> projected total thread-seconds %.0f (%.1f h on 10 threads)\n", tot,
           tot * parents.size() / np, tot * parents.size() / np / 36000.0);
    return 0;
}
