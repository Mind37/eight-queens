// Assembly, part 1: residues of N_q(n) = q! a_q(n) for n = 0..M modulo several primes.
//
// C_k(n) = [z^n] z * sum_key num_key(z) / prod_{m in key}(1 - z^m)   (from engine_k<k>.txt, k = 1..q)
// N_q(n) = sum_j binom(q-1, j-1) C_j(n) N_{q-j}(n),  N_0 = 1.
// The number of primes is chosen so that their product exceeds 2 * B, where B bounds |N_q(n)| for n <= M using only
// the engine's own numerators: |C_k(n)| <= S_k (n+k+1)^(k+1)/(k+1)!  (S_k = sum of |numerator coefficients|; every
// key has at most k+2 factors). So the integers N_q(n) are recovered exactly by CRT (assemble_gf.py).
//
// Usage: assemble_gf <q> <M> <out.txt>
// Output: line 1 the primes; then one line per n: n r_1 r_2 ...
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

typedef unsigned __int128 u128;
typedef __int128 i128;
typedef uint64_t u64;

static u64 mulm(u64 a, u64 b, u64 p) { return (u64)((u128)a * b % p); }
static u64 powm(u64 a, u64 e, u64 p) {
    u64 r = 1;
    while (e) { if (e & 1) r = mulm(r, a, p); a = mulm(a, a, p); e >>= 1; }
    return r;
}
static bool is_prime(u64 n) {
    for (u64 q : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) if (n % q == 0) return n == q;
    u64 d = n - 1;
    int s = 0;
    while (!(d & 1)) { d >>= 1; s++; }
    for (u64 a : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) {
        u64 x = powm(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; r++) { x = mulm(x, x, n); if (x == n - 1) { comp = false; break; } }
        if (comp) return false;
    }
    return true;
}

struct KeyNum {
    std::vector<int> key;
    std::vector<std::pair<int, i128>> num;
};

static i128 parse128(const std::string& s) {
    i128 v = 0;
    bool neg = false;
    for (char c : s) { if (c == '-') neg = true; else if (c >= '0' && c <= '9') v = v * 10 + (c - '0'); }
    return neg ? -v : v;
}

static std::vector<KeyNum> load(int k) {
    std::vector<KeyNum> out;
    const char* pre = getenv("AG_PREFIX");
    std::ifstream in(std::string(pre ? pre : "engine_k") + std::to_string(k) + ".txt");
    if (!in) { fprintf(stderr, "missing engine_k%d.txt\n", k); exit(2); }
    std::string line;
    while (std::getline(in, line)) {
        if (line[0] == '#') continue;
        KeyNum kn;
        size_t tab = line.find('\t');
        std::stringstream ks(line.substr(0, tab));
        std::string tok;
        while (std::getline(ks, tok, ',')) kn.key.push_back(std::stoi(tok));
        std::stringstream ns(line.substr(tab + 1));
        while (ns >> tok) {
            size_t c = tok.find(':');
            kn.num.push_back({std::stoi(tok.substr(0, c)), parse128(tok.substr(c + 1))});
        }
        out.push_back(kn);
    }
    return out;
}

int main(int argc, char** argv) {
    int q = atoi(argv[1]);
    int M = atoi(argv[2]);
    std::string outfn = argv[3];
    std::vector<std::vector<KeyNum>> E(q + 1);
    std::vector<double> logS(q + 1);
    for (int k = 1; k <= q; k++) {
        E[k] = load(k);
        long double s = 0;
        for (auto& kn : E[k]) {
            if ((int)kn.key.size() > k + 2) { fprintf(stderr, "key longer than k+2\n"); return 2; }
            for (auto& e : kn.num) s += fabsl((long double)e.second);
        }
        logS[k] = (double)log2l(s);
    }
    double n = M;
    std::vector<double> lC(q + 1), lN(q + 1);
    for (int k = 1; k <= q; k++) lC[k] = logS[k] + (k + 1) * std::log2(n + k + 1) - std::lgamma(k + 2) / std::log(2.0);
    lN[0] = 0;
    for (int qq = 1; qq <= q; qq++) {
        double mx = -1e300;
        std::vector<double> t;
        for (int j = 1; j <= qq; j++)
            t.push_back((std::lgamma(qq) - std::lgamma(j) - std::lgamma(qq - j + 1)) / std::log(2.0) + lC[j] + lN[qq - j]);
        for (double v : t) mx = std::max(mx, v);
        double s = 0;
        for (double v : t) s += std::exp2(v - mx);
        lN[qq] = mx + std::log2(s);
    }
    int np = (int)std::ceil((lN[q] + 3) / 60.0) + 1;
    fprintf(stderr, "q=%d M=%d: |N_q(n)| < 2^%.1f, using %d primes\n", q, M, lN[q], np);
    std::vector<u64> primes;
    u64 start = (1ULL << 61) - 1;
    if (const char* e = getenv("AG_PRIME_START")) start = strtoull(e, nullptr, 10) | 1;
    fprintf(stderr, "primes below %llu\n", (unsigned long long)start);
    for (u64 c = start; (int)primes.size() < np; c -= 2)
        if (is_prime(c)) primes.push_back(c);
    std::vector<std::vector<u64>> res(np);
    std::vector<std::thread> th;
    for (int pi = 0; pi < np; pi++) {
        th.emplace_back([&, pi]() {
            u64 p = primes[pi];
            std::vector<std::vector<u64>> C(q + 1, std::vector<u64>(M + 1, 0));
            std::vector<u64> s(M + 1);
            for (int k = 1; k <= q; k++) {
                for (auto& kn : E[k]) {
                    std::fill(s.begin(), s.end(), 0);
                    for (auto& e : kn.num) {
                        if (e.first + 1 > M) continue;
                        i128 v = e.second % (i128)p;
                        if (v < 0) v += p;
                        s[e.first + 1] = (s[e.first + 1] + (u64)v) % p;  // z shift
                    }
                    for (int m : kn.key)
                        for (int t = m; t <= M; t++) { u64 v = s[t] + s[t - m]; s[t] = v >= p ? v - p : v; }
                    for (int t = 0; t <= M; t++) { u64 v = C[k][t] + s[t]; C[k][t] = v >= p ? v - p : v; }
                }
            }
            std::vector<std::vector<u64>> N(q + 1, std::vector<u64>(M + 1, 0));
            std::fill(N[0].begin(), N[0].end(), 1);
            std::vector<std::vector<u64>> bin(q + 1, std::vector<u64>(q + 1, 0));
            for (int a = 0; a <= q; a++) { bin[a][0] = 1; for (int b = 1; b <= a; b++) bin[a][b] = (bin[a - 1][b - 1] + (b < a ? bin[a - 1][b] : 0)) % p; }
            for (int qq = 1; qq <= q; qq++)
                for (int t = 0; t <= M; t++) {
                    u64 v = 0;
                    for (int j = 1; j <= qq; j++) v = (v + mulm(bin[qq - 1][j - 1], mulm(C[j][t], N[qq - j][t], p), p)) % p;
                    N[qq][t] = v;
                }
            res[pi] = N[q];
        });
    }
    for (auto& t : th) t.join();
    FILE* f = fopen(outfn.c_str(), "w");
    for (int i = 0; i < np; i++) fprintf(f, "%s%llu", i ? " " : "", (unsigned long long)primes[i]);
    fprintf(f, "\n");
    for (int t = 0; t <= M; t++) {
        fprintf(f, "%d", t);
        for (int i = 0; i < np; i++) fprintf(f, " %llu", (unsigned long long)res[i][t]);
        fprintf(f, "\n");
    }
    fclose(f);
    fprintf(stderr, "wrote %s\n", outfn.c_str());
    return 0;
}
