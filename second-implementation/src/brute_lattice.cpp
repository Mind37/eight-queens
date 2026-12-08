// Validation step 1: the labelled lattice L(A_k) by brute force (no symmetry), mu by the defining recursion,
// compared with the class tables written by `classes`.
// Usage: brute_lattice K classdir
#include <map>
#include "mobius.hpp"

static bool read_classes(const std::string& path, int k, MobiusTable& T, std::map<u128, int>& naut) {
    FILE* fp = fopen(path.c_str(), "r");
    if (!fp) return false;
    char s[4][16];
    int na, cd;
    long long mu;
    while (fscanf(fp, "%15s %15s %15s %15s %d %d %lld", s[0], s[1], s[2], s[3], &na, &cd, &mu) == 7) {
        Flat F;
        F.init_free(k);
        for (int f = 0; f < 4; f++) for (int i = 0; i < k; i++) F.lab[f][i] = (uint8_t)(s[f][i] - '0');
        T.mu[F.key()] = mu;
        naut[F.key()] = na;
    }
    fclose(fp);
    return true;
}

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: brute_lattice K classdir\n"); return 1; }
    int K = atoi(argv[1]);
    std::string dir = argv[2];
    MobiusTable T;
    std::map<u128, int> naut;
    for (int k = 1; k <= K; k++)
        if (!read_classes(dir + "/classes_" + std::to_string(k) + ".txt", k, T, naut)) die("missing class file");
    bool allok = true;
    for (int k = 1; k <= K; k++) {
        // BFS over labelled flats
        std::vector<Flat> flats;
        std::unordered_map<u128, int, U128Hash> idx;
        Flat F0; F0.init_free(k);
        flats.push_back(F0); idx[F0.key()] = 0;
        for (size_t t = 0; t < flats.size(); t++) {
            Flat F = flats[t];
            for (int f = 0; f < 4; f++)
                for (int i = 0; i < k; i++)
                    for (int j = i + 1; j < k; j++) {
                        if (F.same(f, i, j)) continue;
                        Flat G = closure_add(F, f, i, j);
                        if (idx.emplace(G.key(), (int)flats.size()).second) flats.push_back(G);
                    }
        }
        size_t N = flats.size();
        // hyperplane sets as bitmasks (k<=5: 4*10 = 40 bits)
        if (k > 5) die("brute force only for k <= 5");
        std::vector<uint64_t> hm(N);
        std::vector<int> rk(N);
        for (size_t t = 0; t < N; t++) {
            uint64_t m = 0; int b = 0;
            for (int f = 0; f < 4; f++)
                for (int i = 0; i < k; i++)
                    for (int j = i + 1; j < k; j++, b++)
                        if (flats[t].same(f, i, j)) m |= 1ull << b;
            hm[t] = m;
            rk[t] = flats[t].codim();
        }
        std::vector<size_t> order(N);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return rk[a] < rk[b]; });
        std::vector<i64> mu(N, 0);
        for (size_t oi = 0; oi < N; oi++) {
            size_t t = order[oi];
            if (hm[t] == 0) { mu[t] = 1; continue; }
            i64 s = 0;
            for (size_t oj = 0; oj < oi; oj++) {
                size_t u = order[oj];
                if (rk[u] >= rk[t]) break;
                if ((hm[u] & ~hm[t]) == 0) s += mu[u];
            }
            mu[t] = -s;
        }
        // compare
        long long conn = 0, bad = 0, sumMu = 0;
        std::map<u128, long long> orbitCount;
        std::map<int, long long> charpoly;  // coefficient of t^dim
        for (size_t t = 0; t < N; t++) {
            sumMu += mu[t];
            charpoly[2 * k - rk[t]] += mu[t];
            i64 m2 = T.get(flats[t]);
            if (m2 != mu[t]) {
                bad++;
                if (bad < 5) fprintf(stderr, "  mismatch %s brute %lld class %lld\n", flats[t].str().c_str(),
                                     (long long)mu[t], (long long)m2);
            }
            if (is_connected(flats[t])) {
                conn++;
                orbitCount[canonical(flats[t], false).code]++;
            }
        }
        long long orbitSum = 0, orbitBad = 0, nclass = 0;
        // classes with this k: key = k << (12k) | labels
        for (auto& kv : naut) {
            if ((int)(kv.first >> (12 * k)) != k) continue;
            nclass++;
            long long os = 4 * factorial(k) / kv.second;
            orbitSum += os;
            if (orbitCount[kv.first] != os) orbitBad++;
        }
        bool ok = bad == 0 && orbitBad == 0 && orbitSum == conn && (long long)orbitCount.size() == nclass && sumMu == 0;
        // characteristic polynomial sign alternation: coefficient of t^dim has sign (-1)^(codim)
        bool alt = true;
        for (auto& kv : charpoly) {
            int codim = 2 * k - kv.first;
            if (kv.second == 0 || ((kv.second > 0) != (codim % 2 == 0))) alt = false;
        }
        if (k == 1) ok = bad == 0 && orbitBad == 0 && orbitSum == conn;  // one-element lattice: sum mu = 1
        printf("k=%d: labelled flats %zu, connected %lld, classes %lld, orbit sum %lld, mu mismatches %lld, "
               "orbit mismatches %lld, sum mu %lld, char poly alternates %s -> %s\n",
               k, N, conn, nclass, orbitSum, bad, orbitBad, sumMu, alt ? "yes" : "NO", ok && alt ? "PASS" : "FAIL");
        printf("   characteristic polynomial (t^dim: coeff):");
        for (auto it = charpoly.rbegin(); it != charpoly.rend(); ++it) printf(" t^%d:%lld", it->first, it->second);
        printf("\n");
        if (!(ok && alt)) allok = false;
    }
    printf(allok ? "ALL PASS\n" : "SOME FAIL\n");
    return allok ? 0 : 1;
}
