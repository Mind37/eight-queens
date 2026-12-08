// Validation step 3: for sampled classes, compare L_F(n) from the Ehrhart series with a brute-force count of
// integer points of F in [1,n]^{2k}. The brute force walks the box coordinate by coordinate and checks the pair
// equations directly (it never uses the lattice basis).
// Usage: test_polytopes classes_file k per_dim nmax [sublattice_index]
#include <chrono>
#include <map>
#include "ehrhart.hpp"

static long long brute_count(const Flat& F, int n) {
    int k = F.k;
    std::vector<std::vector<int>> eqAt(k);  // equations checked after queen j is placed: (f, i)
    for (int f = 0; f < 4; f++)
        for (int j = 0; j < k; j++)
            if (F.lab[f][j] != j) eqAt[j].push_back(f * 16 + F.lab[f][j]);
    int x[KMAX], y[KMAX];
    long long cnt = 0;
    std::function<void(int)> rec = [&](int j) {
        if (j == k) { cnt++; return; }
        for (int a = 1; a <= n; a++)
            for (int b = 1; b <= n; b++) {
                bool ok = true;
                for (int e : eqAt[j]) {
                    int f = e / 16, i = e % 16;
                    int vi = f == 0 ? x[i] : f == 1 ? y[i] : f == 2 ? x[i] - y[i] : x[i] + y[i];
                    int vj = f == 0 ? a : f == 1 ? b : f == 2 ? a - b : a + b;
                    if (vi != vj) { ok = false; break; }
                }
                if (!ok) continue;
                x[j] = a; y[j] = b;
                rec(j + 1);
            }
    };
    rec(0);
    return cnt;
}

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage: test_polytopes classes_file k per_dim nmax [sublattice]\n"); return 1; }
    const char* path = argv[1];
    int k = atoi(argv[2]), per = atoi(argv[3]), nmax = atoi(argv[4]);
    int sub = argc > 5 ? atoi(argv[5]) : 0;
    FILE* fp = fopen(path, "r");
    if (!fp) die("cannot open classes file");
    char s[4][16];
    int na, cd;
    long long mu;
    std::map<int, std::vector<Flat>> byDim;
    while (fscanf(fp, "%15s %15s %15s %15s %d %d %lld", s[0], s[1], s[2], s[3], &na, &cd, &mu) == 7) {
        Flat F;
        F.init_free(k);
        for (int f = 0; f < 4; f++) for (int i = 0; i < k; i++) F.lab[f][i] = (uint8_t)(s[f][i] - '0');
        byDim[2 * k - cd].push_back(F);
    }
    fclose(fp);
    int fails = 0, tested = 0;
    for (auto& kv : byDim) {
        int dim = kv.first;
        auto& v = kv.second;
        // deterministic spread sample
        int take = std::min<int>(per, (int)v.size());
        for (int t = 0; t < take; t++) {
            const Flat& F = v[(size_t)t * v.size() / take];
            auto t0 = std::chrono::steady_clock::now();
            EhrhartResult R = ehrhart_of(F, sub);
            double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            int nm = dim >= 9 ? std::min(nmax, 4) : dim >= 7 ? std::min(nmax, 5) : nmax;
            auto ser = R.E.series(nm);
            bool ok = true;
            std::string detail;
            for (int n = 1; n <= nm; n++) {
                long long b = brute_count(F, n);
                long long e = (long long)ser[n - 1];
                if (b != e) { ok = false; detail += " n=" + std::to_string(n) + ":" + std::to_string(e) + "!=" + std::to_string(b); }
            }
            tested++;
            if (!ok) fails++;
            printf("dim %d %s verts %lld simp %lld faces %lld pts %lld maxden %d %.1fms %s%s\n", dim, F.str().c_str(),
                   R.st.verts, R.st.simplices, R.st.faces, R.st.points, R.st.maxden, ms, ok ? "OK" : "FAIL", detail.c_str());
        }
    }
    printf("tested %d, failed %d\n", tested, fails);
    return fails ? 1 : 0;
}
