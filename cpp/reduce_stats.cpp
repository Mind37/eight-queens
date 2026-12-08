// Test 4(a): how many distinct lattice-point problems do the connected eight-queen classes contain?
// A flat in which queens i and j coincide (same column and row block) has the same board-point count as the flat
// with queen j deleted (its coordinates are copies). Collapse coincident queens, canonicalise the collapsed k'-queen
// flat under the same group, and count distinct results, by k' and by dimension.
// Usage: reduce_stats classes_q8.tsv
#define NO_MAIN
#include "canon_flats.cpp"
#include <fstream>
#include <map>
#include <set>
#include <sstream>

int main(int argc, char** argv) {
    std::ifstream in(argv[1]);
    std::string line;
    int k = 0;
    std::set<std::pair<int, u128>> distinct;
    std::map<std::pair<int, int>, uint64_t> byk;      // (k', dim) -> classes
    std::map<std::pair<int, int>, uint64_t> byk_dist; // (k', dim) -> distinct
    std::set<std::tuple<int, int, u128>> seen;
    uint64_t nconn = 0;
    while (std::getline(in, line)) {
        if (line[0] == '#') continue;
        std::istringstream ss(line);
        std::string id, rank, orbit, mu, conn, parts;
        std::getline(ss, id, '\t'); std::getline(ss, rank, '\t'); std::getline(ss, orbit, '\t');
        std::getline(ss, mu, '\t'); std::getline(ss, conn, '\t'); std::getline(ss, parts, '\t');
        if (conn != "1") continue;
        nconn++;
        Parts p;
        int t = 0, i = 0;
        for (char c : parts) {
            if (c == ';') { t++; i = 0; continue; }
            if (c < '0' || c > '9') continue;
            p[t][i++] = c - '0';
        }
        k = i;
        int dim = 2 * k - atoi(rank.c_str());
        std::vector<int> keep;
        for (int a = 0; a < k; a++) {
            bool dup = false;
            for (int b : keep)
                if (p[0][a] == p[0][b] && p[1][a] == p[1][b]) { dup = true; break; }
            if (!dup) keep.push_back(a);
        }
        int kk = keep.size();
        Parts sp;
        for (int tt = 0; tt < 4; tt++) {
            int map[8];
            for (int b = 0; b < 8; b++) map[b] = -1;
            int nb = 0;
            for (int b = 0; b < 8; b++) sp[tt][b] = 0;
            for (int a = 0; a < kk; a++) {
                int bl = p[tt][keep[a]];
                if (map[bl] < 0) map[bl] = nb++;
                sp[tt][a] = map[bl];
            }
        }
        setup(kk);
        CanonOut co = canon(sp, kk);
        byk[{kk, dim}]++;
        if (seen.insert({kk, dim, co.code}).second) byk_dist[{kk, dim}]++;
    }
    printf("connected classes read: %llu\n", (unsigned long long)nconn);
    printf("k'\tdim\tclasses\tdistinct problems\n");
    uint64_t tot = 0;
    for (auto& kv : byk) {
        printf("%d\t%d\t%llu\t%llu\n", kv.first.first, kv.first.second, (unsigned long long)kv.second,
               (unsigned long long)byk_dist[kv.first]);
        tot += byk_dist[kv.first];
    }
    printf("total distinct problems: %llu\n", (unsigned long long)tot);
}
