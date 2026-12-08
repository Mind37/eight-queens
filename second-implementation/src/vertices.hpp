// Vertices of Q = {u ∈ R^d : 0 <= R_c·u <= 1 for every row c} by basis enumeration:
// depth-first over the rows in order; at a row independent of the rows already chosen we branch
// {tight at 0, tight at 1, strictly inside}. A vertex v is reached exactly once, along its lexicographically
// first tight basis. Branches are pruned by an LP feasibility test in floating point (only clear infeasibility
// prunes); every leaf is verified exactly.
#pragma once
#include <cmath>
#include <functional>
#include <unordered_set>
#include "lattice.hpp"

struct HVec {               // homogeneous integer vector: point = x / h, h > 0
    std::vector<i64> x;
    i64 h;
};

// --- tiny dense LP: feasibility of { z : A z <= b } with z free (phase 1 of the simplex method, Bland's rule).
// Returns false only if clearly infeasible; on success writes a feasible point to zout.
static const int LPM = 64, LPV = 2 * 16 + 2 * LPM + 1;
inline bool lp_feasible_fixed(int m, int nz, const double (*A)[16], const double* b, double* zout) {
    if (m == 0) { for (int j = 0; j < nz; j++) zout[j] = 0; return true; }
    int nv = 2 * nz + 2 * m;
    static thread_local double T[LPM + 1][LPV];
    int basis[LPM];
    for (int i = 0; i <= m; i++) for (int j = 0; j <= nv; j++) T[i][j] = 0.0;
    for (int i = 0; i < m; i++) {
        double sg = b[i] < 0 ? -1.0 : 1.0;
        for (int j = 0; j < nz; j++) { T[i][j] = sg * A[i][j]; T[i][nz + j] = -sg * A[i][j]; }
        T[i][2 * nz + i] = sg;
        T[i][nv] = sg * b[i];
        if (sg < 0) { T[i][2 * nz + m + i] = 1.0; basis[i] = 2 * nz + m + i; }
        else basis[i] = 2 * nz + i;
    }
    for (int i = 0; i < m; i++)
        if (basis[i] >= 2 * nz + m) {
            for (int j = 0; j <= nv; j++) T[m][j] -= T[i][j];
            T[m][basis[i]] = 0.0;
        }
    const double eps = 1e-9;
    for (int it = 0; it < 1000; it++) {
        int pc = -1;
        for (int j = 0; j < nv; j++) if (T[m][j] < -eps) { pc = j; break; }
        if (pc < 0) break;
        int pr = -1;
        double best = 0;
        for (int i = 0; i < m; i++)
            if (T[i][pc] > eps) {
                double q = T[i][nv] / T[i][pc];
                if (pr < 0 || q < best - 1e-12 || (std::fabs(q - best) <= 1e-12 && basis[i] < basis[pr])) { pr = i; best = q; }
            }
        if (pr < 0) break;
        double pv = T[pr][pc];
        for (int j = 0; j <= nv; j++) T[pr][j] /= pv;
        for (int i = 0; i <= m; i++)
            if (i != pr && T[i][pc] != 0.0) {
                double f = T[i][pc];
                for (int j = 0; j <= nv; j++) T[i][j] -= f * T[pr][j];
            }
        basis[pr] = pc;
    }
    if (-T[m][nv] >= 1e-7) return false;
    double x[2 * 16];
    for (int j = 0; j < 2 * nz; j++) x[j] = 0;
    for (int i = 0; i < m; i++) if (basis[i] < 2 * nz) x[basis[i]] = T[i][nv];
    for (int j = 0; j < nz; j++) zout[j] = x[j] - x[nz + j];
    return true;
}

struct Polytope {
    int d = 0;
    std::vector<std::vector<i64>> rows;  // distinct coordinate functionals R_c (in Λ coordinates)
    std::vector<HVec> verts;
    long long lp_calls = 0, leaves = 0;
};

// exact solve of the d x d system rows[T] u = vals[T]; returns false if singular. Output homogeneous (x, h).
inline bool solve_exact(const std::vector<std::vector<i64>>& M, const std::vector<i64>& rhs, int d, HVec& out) {
    // fraction-free Gauss–Jordan in i128
    std::vector<std::vector<i128>> A(d, std::vector<i128>(d + 1));
    for (int i = 0; i < d; i++) { for (int j = 0; j < d; j++) A[i][j] = M[i][j]; A[i][d] = rhs[i]; }
    auto g128 = [](i128 a, i128 b) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { i128 t = a % b; a = b; b = t; } return a; };
    for (int c = 0; c < d; c++) {
        int p = -1;
        for (int i = c; i < d; i++) if (A[i][c] != 0) { p = i; break; }
        if (p < 0) return false;
        std::swap(A[c], A[p]);
        for (int i = 0; i < d; i++) {
            if (i == c || A[i][c] == 0) continue;
            i128 a = A[c][c], b = A[i][c], g = g128(a, b);
            a /= g; b /= g;
            i128 gg = 0;
            for (int j = 0; j <= d; j++) { A[i][j] = A[i][j] * a - A[c][j] * b; gg = g128(gg, A[i][j]); }
            if (gg > 1) for (int j = 0; j <= d; j++) A[i][j] /= gg;
        }
    }
    // u_i = A[i][d] / A[i][i]; common denominator
    i128 h = 1;
    for (int i = 0; i < d; i++) {
        i128 a = A[i][i] < 0 ? -A[i][i] : A[i][i];
        i128 num = A[i][d] < 0 ? -A[i][d] : A[i][d];
        i128 g = g128(a, num);
        i128 den = g ? a / g : 1;
        h = h / g128(h, den) * den;
    }
    out.h = (i64)h;
    out.x.assign(d, 0);
    for (int i = 0; i < d; i++) out.x[i] = (i64)(A[i][d] * (h / (A[i][i] < 0 ? -A[i][i] : A[i][i])) * (A[i][i] < 0 ? -1 : 1));
    return true;
}

inline void enumerate_vertices(Polytope& P) {
    int d = P.d, m = (int)P.rows.size();
    // chosen: row index and value; open rows
    std::vector<int> chosen, val;
    std::vector<int> state(m, -1);  // -1 undecided, 0/1 tight, 2 open, 3 dependent
    if (2 * m > LPM || d > 16) die("LP size");
    double pt[16];
    bool havePt = false;
    // suffix rank: rank of rows[c..m-1] (for the reachability prune)
    std::function<void(int, Span&)> dfs;
    dfs = [&](int c, Span& S) {
        if (S.r == d) {
            P.leaves++;
            std::vector<std::vector<i64>> M;
            std::vector<i64> rhs;
            for (size_t i = 0; i < chosen.size(); i++) { M.push_back(P.rows[chosen[i]]); rhs.push_back(val[i]); }
            HVec v;
            if (!solve_exact(M, rhs, d, v)) die("vertex solve: singular");
            // check every row: 0 <= R.v <= 1, open rows strictly inside
            for (int r = 0; r < m; r++) {
                i128 s = 0;
                for (int j = 0; j < d; j++) s += (i128)P.rows[r][j] * v.x[j];
                if (s < 0 || s > v.h) return;
                if (state[r] == 2 && (s == 0 || s == v.h)) return;
            }
            P.verts.push_back(v);
            return;
        }
        if (c == m) return;
        // reachability: rank(chosen ∪ rows[c..]) must reach d
        {
            Span T = S;
            for (int r = c; r < m && T.r < d; r++) T.add(P.rows[r].data());
            if (T.r < d) return;
        }
        if (S.contains(P.rows[c].data())) {  // dependent row: no branching
            state[c] = 3;
            dfs(c + 1, S);
            state[c] = -1;
            return;
        }
        // LP prune: equalities for chosen rows, bounds for all rows (open rows relaxed to closed bounds).
        // Skipped when the last feasible point already satisfies this node's constraints.
        {
            bool ok = havePt;
            for (int r = 0; r < m && ok; r++) {
                double v = 0;
                for (int j = 0; j < d; j++) v += (double)P.rows[r][j] * pt[j];
                if (state[r] == 0 || state[r] == 1) { if (std::fabs(v - state[r]) > 1e-9) ok = false; }
                else if (v < -1e-9 || v > 1 + 1e-9) ok = false;
            }
            if (!ok) {
                P.lp_calls++;
                static thread_local double A[LPM][16];
                double b[LPM];
                int mm = 0;
                for (int r = 0; r < m; r++) {
                    for (int j = 0; j < d; j++) { A[mm][j] = (double)P.rows[r][j]; A[mm + 1][j] = -A[mm][j]; }
                    if (state[r] == 0 || state[r] == 1) { b[mm] = state[r]; b[mm + 1] = -state[r]; }
                    else { b[mm] = 1.0; b[mm + 1] = 0.0; }
                    mm += 2;
                }
                if (!lp_feasible_fixed(mm, d, A, b, pt)) return;
                havePt = true;
            }
        }
        for (int br = 0; br < 3; br++) {
            if (br < 2) {
                Span S2 = S;
                S2.add(P.rows[c].data());
                state[c] = br;
                chosen.push_back(c); val.push_back(br);
                dfs(c + 1, S2);
                chosen.pop_back(); val.pop_back();
            } else {
                state[c] = 2;
                dfs(c + 1, S);
            }
            state[c] = -1;
        }
    };
    Span S0(d);
    dfs(0, S0);
}
