// Direct count of a_q(n): ways to place q mutually nonattacking queens on an n x n board.
// Independent of the generating-function pipeline in connected/: plain row-by-row backtracking
// with bitmasks (at most one queen per row), and the last two queens counted in closed form:
// for two later rows s < t with free-cell sets F_s, F_t, the nonattacking pairs are
//   |F_s||F_t| - |F_s & F_t| - |(F_s << d) & F_t| - |(F_s >> d) & F_t|,  d = t - s
// (same column, and the two diagonals). Work is split over all placements of the first
// two queens and shared among threads.
// Usage: ./count_direct q n [threads]      (n <= 30, q >= 2)
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>
typedef uint64_t u64;
typedef unsigned __int128 u128;
static int N, Q;
static u64 FULL;
struct State { int row, k; u64 cols, ld, rd; };  // ld/rd: diagonal attacks as seen at `row`

static inline u64 freeAt(const State& s, int d) {
    return FULL & ~(s.cols | (s.ld << d) | (s.rd >> d));
}

static u128 countPairs(const State& s) {
    u64 F[32]; int m = 0; int rows[32];
    for (int r = s.row; r < N; r++) { u64 f = freeAt(s, r - s.row); if (f) { F[m] = f; rows[m] = r; m++; } }
    u128 tot = 0;
    for (int i = 0; i < m; i++) {
        u64 a = F[i]; u64 pa = __builtin_popcountll(a);
        for (int j = i + 1; j < m; j++) {
            u64 b = F[j]; int d = rows[j] - rows[i];
            u64 bad = __builtin_popcountll(a & b) + __builtin_popcountll((a << d) & b) + __builtin_popcountll((a >> d) & b);
            tot += pa * (u64)__builtin_popcountll(b) - bad;
        }
    }
    return tot;
}

static u128 rec(const State& s) {
    if (s.k == Q - 2) return countPairs(s);
    u128 tot = 0;
    for (int r = s.row; r < N; r++) {
        int d = r - s.row;
        u64 ld = s.ld << d, rd = s.rd >> d;
        u64 f = FULL & ~(s.cols | ld | rd);
        while (f) {
            u64 b = f & -f; f ^= b;
            State t{r + 1, s.k + 1, s.cols | b, (ld | b) << 1, (rd | b) >> 1};
            tot += rec(t);
        }
    }
    return tot;
}

static void expand(const State& s, int depth, std::vector<State>& out) {
    if (s.k == depth || s.k == Q - 2) { out.push_back(s); return; }
    for (int r = s.row; r < N; r++) {
        int d = r - s.row;
        u64 ld = s.ld << d, rd = s.rd >> d;
        u64 f = FULL & ~(s.cols | ld | rd);
        while (f) {
            u64 b = f & -f; f ^= b;
            expand(State{r + 1, s.k + 1, s.cols | b, (ld | b) << 1, (rd | b) >> 1}, depth, out);
        }
    }
}

static void print128(u128 x) {
    char buf[64]; int i = 63; buf[i] = 0;
    if (x == 0) buf[--i] = '0';
    while (x) { buf[--i] = '0' + (int)(x % 10); x /= 10; }
    printf("%s", buf + i);
}

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s q n [threads]\n", argv[0]); return 1; }
    Q = atoi(argv[1]); N = atoi(argv[2]);
    int T = argc > 3 ? atoi(argv[3]) : 1;
    if (Q < 2 || N < 1 || N > 30) { fprintf(stderr, "need q >= 2, 1 <= n <= 30\n"); return 1; }
    FULL = (N == 64) ? ~0ULL : ((1ULL << N) - 1);
    auto t0 = std::chrono::steady_clock::now();
    std::vector<State> tasks;
    expand(State{0, 0, 0, 0, 0}, 2, tasks);
    std::atomic<size_t> next(0);
    std::vector<u128> part(T, 0);
    std::vector<std::thread> th;
    for (int i = 0; i < T; i++)
        th.emplace_back([&, i] {
            u128 acc = 0;
            for (size_t j; (j = next.fetch_add(1)) < tasks.size();) acc += rec(tasks[j]);
            part[i] = acc;
        });
    for (auto& x : th) x.join();
    u128 tot = 0;
    for (auto p : part) tot += p;
    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("a_%d(%d) = ", Q, N); print128(tot); printf("\t(%zu tasks, %d threads, %.1f s)\n", tasks.size(), T, sec);
    return 0;
}
