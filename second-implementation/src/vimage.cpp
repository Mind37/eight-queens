// For each connected class: the image I ⊆ V of its stabiliser (V = Klein group on forms, index XOR).
// Output: counts per I-mask (bit g set iff g ∈ I). Used to count classes of all flats by Burnside (count_all.py).
// Usage: vimage classes_file k threads
#include <atomic>
#include <thread>
#include "core.hpp"

int main(int argc, char** argv) {
    int k = atoi(argv[2]), nth = atoi(argv[3]);
    std::vector<Flat> cls;
    FILE* fp = fopen(argv[1], "r");
    char s[4][16];
    int na, cd;
    long long mu;
    while (fscanf(fp, "%15s %15s %15s %15s %d %d %lld", s[0], s[1], s[2], s[3], &na, &cd, &mu) == 7) {
        Flat F;
        F.init_free(k);
        for (int f = 0; f < 4; f++) for (int i = 0; i < k; i++) F.lab[f][i] = (uint8_t)(s[f][i] - '0');
        cls.push_back(F);
    }
    fclose(fp);
    std::vector<std::array<long long, 16>> cnt(nth);
    for (auto& c : cnt) c.fill(0);
    std::atomic<size_t> next(0);
    auto worker = [&](int tid) {
        for (;;) {
            size_t i = next++;
            if (i >= cls.size()) break;
            CanonResult R = canonical(cls[i], true);
            int g0 = R.leaves[0].first, mask = 0;
            for (auto& L : R.leaves) mask |= 1 << (L.first ^ g0);
            cnt[tid][mask]++;
        }
    };
    std::vector<std::thread> th;
    for (int t = 0; t < nth; t++) th.emplace_back(worker, t);
    for (auto& t : th) t.join();
    for (int m = 0; m < 16; m++) {
        long long c = 0;
        for (auto& a : cnt) c += a[m];
        if (c) printf("%d %d %lld\n", k, m, c);
    }
    return 0;
}
