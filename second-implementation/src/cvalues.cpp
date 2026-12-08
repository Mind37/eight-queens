// Exact values of C_k(n), n = 0..T, from a C_k file (sig/num terms):  C_k(x) = x * Σ num(x) / Π_{h∈sig} (1 - x^h).
// Expansion is prefix sums only (additions), done in a fixed-width 384-bit two's-complement integer with overflow
// detection on the final values (|value| < 2^380 is checked by a guard on the top limb's sign extension).
// Usage: cvalues C_k.txt T threads out.txt     (out: one decimal integer per line, n = 0..T)
#include <atomic>
#include <thread>
#include "core.hpp"

static const int LIMBS = 6;
struct Big {
    uint64_t w[LIMBS];
    void zero() { for (int i = 0; i < LIMBS; i++) w[i] = 0; }
    void add(const Big& o) {
        unsigned __int128 c = 0;
        for (int i = 0; i < LIMBS; i++) { c += (unsigned __int128)w[i] + o.w[i]; w[i] = (uint64_t)c; c >>= 64; }
    }
    void from_i128(i128 v) {
        uint64_t fill = v < 0 ? ~0ull : 0;
        w[0] = (uint64_t)v; w[1] = (uint64_t)((u128)v >> 64);
        for (int i = 2; i < LIMBS; i++) w[i] = fill;
    }
    bool neg() const { return w[LIMBS - 1] >> 63; }
    // headroom check: top limb must be pure sign extension of bit 319
    bool safe() const {
        uint64_t s = (w[LIMBS - 2] >> 63) ? ~0ull : 0;
        return w[LIMBS - 1] == s;
    }
    std::string str() const {
        Big a = *this;
        bool n = a.neg();
        if (n) { for (int i = 0; i < LIMBS; i++) a.w[i] = ~a.w[i]; Big one; one.zero(); one.w[0] = 1; a.add(one); }
        std::string s;
        bool nz = true;
        while (nz) {
            unsigned __int128 r = 0;
            nz = false;
            for (int i = LIMBS - 1; i >= 0; i--) {
                unsigned __int128 cur = (r << 64) | a.w[i];
                a.w[i] = (uint64_t)(cur / 10);
                r = cur % 10;
                if (a.w[i]) nz = true;
            }
            s += char('0' + (int)r);
        }
        if (n && s != "0") s += '-';
        std::reverse(s.begin(), s.end());
        return s;
    }
};

static i128 parse128(const char* s, const char** end) {
    bool n = false;
    while (*s == ' ') s++;
    if (*s == '-') { n = true; s++; }
    i128 v = 0;
    while (*s >= '0' && *s <= '9') {
        i128 nv;
        if (__builtin_mul_overflow(v, (i128)10, &nv) || __builtin_add_overflow(nv, (i128)(*s - '0'), &v)) die("parse overflow");
        s++;
    }
    *end = s;
    return n ? -v : v;
}

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage: cvalues C_k.txt T threads out.txt\n"); return 1; }
    int T = atoi(argv[2]), nth = atoi(argv[3]);
    struct Term { std::vector<int> sig; std::vector<i128> num; };
    std::vector<Term> terms;
    {
        FILE* fp = fopen(argv[1], "r");
        if (!fp) die("cannot open");
        std::vector<char> buf(1 << 26);
        Term cur;
        while (fgets(buf.data(), (int)buf.size(), fp)) {
            if (strlen(buf.data()) >= buf.size() - 2) die("line too long");
            if (!strncmp(buf.data(), "sig ", 4)) {
                cur.sig.clear();
                const char* p = buf.data() + 4;
                if (*p != '-') {
                    while (*p >= '0' && *p <= '9') {
                        cur.sig.push_back(atoi(p));
                        while (*p >= '0' && *p <= '9') p++;
                        if (*p == ',') p++;
                    }
                }
            } else if (!strncmp(buf.data(), "num", 3)) {
                cur.num.clear();
                const char* p = buf.data() + 3;
                while (*p == ' ') {
                    const char* e;
                    cur.num.push_back(parse128(p, &e));
                    p = e;
                }
                terms.push_back(cur);
            }
        }
        fclose(fp);
    }
    std::vector<std::vector<Big>> acc(nth, std::vector<Big>(T + 1));
    for (auto& a : acc) for (auto& b : a) b.zero();
    std::atomic<size_t> next(0);
    auto worker = [&](int tid) {
        std::vector<Big> s(T);
        for (;;) {
            size_t i = next++;
            if (i >= terms.size()) break;
            const Term& tm = terms[i];
            for (int t = 0; t < T; t++) s[t].zero();
            for (size_t h = 0; h < tm.num.size() && (int)h < T; h++) s[h].from_i128(tm.num[h]);
            for (int den : tm.sig)
                for (int t = den; t < T; t++) s[t].add(s[t - den]);
            for (int t = 0; t < T; t++) acc[tid][t + 1].add(s[t]);  // times x
        }
    };
    std::vector<std::thread> th;
    for (int t = 0; t < nth; t++) th.emplace_back(worker, t);
    for (auto& t : th) t.join();
    for (int t = 1; t < nth; t++) for (int n = 0; n <= T; n++) acc[0][n].add(acc[t][n]);
    FILE* fo = fopen(argv[4], "w");
    for (int n = 0; n <= T; n++) {
        if (!acc[0][n].safe()) die("value exceeds 320-bit headroom");
        fprintf(fo, "%s\n", acc[0][n].str().c_str());
    }
    fclose(fo);
    fprintf(stderr, "%zu terms, %d values written\n", terms.size(), T + 1);
    return 0;
}
