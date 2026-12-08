// Lattice Λ_F = F ∩ Z^N (N = 2k) and the polytope Q_F = F ∩ [0,1]^N in Λ_F coordinates.
// Method: RREF over Q of the equations; free coordinates t ∈ Z^d; Λ_F ≅ {t : M t ∈ Z^r} = {t : Nm t ≡ 0 (mod Dn)};
// diagonalise Nm by my own Smith-type reduction (row and column operations), keeping the column transform.
#pragma once
#include "core.hpp"

typedef std::vector<std::vector<i64>> Mat;

inline i64 mulc(i64 a, i64 b) { i64 r; if (__builtin_mul_overflow(a, b, &r)) die("i64 mul overflow"); return r; }
inline i64 addc(i64 a, i64 b) { i64 r; if (__builtin_add_overflow(a, b, &r)) die("i64 add overflow"); return r; }
inline i64 floordiv(i64 a, i64 b) { i64 q = a / b; if ((a % b != 0) && ((a < 0) != (b < 0))) q--; return q; }

// Diagonalise A (rows x cols) by unimodular row and column operations: P A Q = diag(s).
// Returns s (length min(rows,cols), s_i >= 0) and Q (cols x cols, unimodular). P is not needed.
inline std::vector<i64> smith_diag(Mat A, Mat& Q) {
    int R = (int)A.size(), C = R ? (int)A[0].size() : 0;
    Q.assign(C, std::vector<i64>(C, 0));
    for (int i = 0; i < C; i++) Q[i][i] = 1;
    auto colop = [&](int dst, int src, i64 mlt) {  // col dst -= mlt * col src
        if (!mlt) return;
        for (int r = 0; r < R; r++) A[r][dst] = addc(A[r][dst], -mulc(mlt, A[r][src]));
        for (int r = 0; r < C; r++) Q[r][dst] = addc(Q[r][dst], -mulc(mlt, Q[r][src]));
    };
    auto colswap = [&](int a, int b) {
        for (int r = 0; r < R; r++) std::swap(A[r][a], A[r][b]);
        for (int r = 0; r < C; r++) std::swap(Q[r][a], Q[r][b]);
    };
    auto rowop = [&](int dst, int src, i64 mlt) {
        if (!mlt) return;
        for (int c = 0; c < C; c++) A[dst][c] = addc(A[dst][c], -mulc(mlt, A[src][c]));
    };
    int n = std::min(R, C);
    std::vector<i64> s(n, 0);
    for (int t = 0; t < n; t++) {
        for (;;) {
            // smallest nonzero |entry| in the remaining block
            int br = -1, bc = -1;
            i64 bv = 0;
            for (int r = t; r < R; r++)
                for (int c = t; c < C; c++)
                    if (A[r][c] != 0 && (br < 0 || llabs(A[r][c]) < bv)) { br = r; bc = c; bv = llabs(A[r][c]); }
            if (br < 0) return s;  // rest is zero
            std::swap(A[t], A[br]);
            colswap(t, bc);
            bool clean = true;
            for (int r = t + 1; r < R; r++) {
                rowop(r, t, A[r][t] / A[t][t]);
                if (A[r][t]) clean = false;
            }
            for (int c = t + 1; c < C; c++) {
                colop(c, t, A[t][c] / A[t][t]);
                if (A[t][c]) clean = false;
            }
            if (clean) break;
        }
        s[t] = llabs(A[t][t]);
    }
    return s;
}

struct LatticeF {
    int N = 0, d = 0;          // ambient dimension, dim F
    Mat B;                     // N x d basis of Λ_F (columns)
    i64 index_free = 1;        // [Z^d : image of Λ_F in the free coordinates]
};

// Basis of F ∩ Z^N. If sublattice_test > 0, replace the basis by an index-`sublattice_test` sublattice (used only to
// show that the brute-force check catches a wrong lattice).
inline LatticeF lattice_of(const Flat& F, int sublattice_test = 0) {
    int N = 2 * F.k;
    // equations: rows of the span
    Span S = F.span();
    int r = S.r;
    // RREF over Q, stored as integer rows with a per-row denominator: row t: piv coordinate = sum over free.
    // Do Gauss–Jordan with fractions represented by i64 numerators and a common row scale.
    std::vector<std::vector<i64>> E(r, std::vector<i64>(N));
    for (int t = 0; t < r; t++) for (int c = 0; c < N; c++) E[t][c] = S.row[t][c];
    std::vector<int> piv(r);
    for (int t = 0; t < r; t++) piv[t] = S.piv[t];
    // Gauss–Jordan: clear pivot columns above
    for (int t = r - 1; t >= 0; t--) {
        int p = piv[t];
        for (int u = 0; u < t; u++) {
            if (E[u][p] == 0) continue;
            i64 a = E[t][p], b = E[u][p], g = gcd64(a, b);
            a /= g; b /= g;
            for (int c = 0; c < N; c++) E[u][c] = addc(mulc(E[u][c], a), -mulc(E[t][c], b));
            Span::normalize(E[u].data(), N);
        }
    }
    std::vector<bool> isPiv(N, false);
    for (int t = 0; t < r; t++) isPiv[piv[t]] = true;
    std::vector<int> fr;
    for (int c = 0; c < N; c++) if (!isPiv[c]) fr.push_back(c);
    int d = (int)fr.size();
    // pivot p: E[t][p] * x_p + sum_free E[t][f] x_f = 0  ->  x_p = sum (-E[t][f]/E[t][p]) x_f
    i64 Dn = 1;
    for (int t = 0; t < r; t++) { i64 a = llabs(E[t][piv[t]]); Dn = Dn / gcd64(Dn, a) * a; }
    Mat Nm(r, std::vector<i64>(d));
    for (int t = 0; t < r; t++) {
        i64 a = E[t][piv[t]];
        for (int j = 0; j < d; j++) Nm[t][j] = mulc(-E[t][fr[j]], Dn / a);  // = Dn * coefficient
    }
    // Λ' = {t : Nm t ≡ 0 mod Dn}
    Mat Q;
    std::vector<i64> s = r ? smith_diag(Nm, Q) : std::vector<i64>();
    if (!r) { Q.assign(d, std::vector<i64>(d, 0)); for (int i = 0; i < d; i++) Q[i][i] = 1; }
    std::vector<i64> cfac(d, 1);
    for (int i = 0; i < (int)s.size() && i < d; i++) cfac[i] = Dn / gcd64(Dn, s[i]);
    if (sublattice_test > 0) cfac[0] *= sublattice_test;
    LatticeF L;
    L.N = N; L.d = d;
    L.index_free = 1;
    for (int i = 0; i < d; i++) L.index_free *= cfac[i];
    // free-coordinate basis T = Q diag(cfac); full basis B = E T
    Mat T(d, std::vector<i64>(d));
    for (int a = 0; a < d; a++) for (int b = 0; b < d; b++) T[a][b] = mulc(Q[a][b], cfac[b]);
    L.B.assign(N, std::vector<i64>(d, 0));
    for (int j = 0; j < d; j++) L.B[fr[j]] = T[j];
    for (int t = 0; t < r; t++) {
        int p = piv[t];
        for (int b = 0; b < d; b++) {
            i64 acc = 0;
            for (int j = 0; j < d; j++) acc = addc(acc, mulc(Nm[t][j], T[j][b]));
            if (acc % Dn != 0) die("lattice: basis vector not integral");
            L.B[p][b] = acc / Dn;
        }
    }
    // sanity: every basis vector satisfies the equations
    for (int b = 0; b < d; b++) {
        i64 v[2 * KMAX];
        for (int c = 0; c < N; c++) v[c] = L.B[c][b];
        for (int t = 0; t < r; t++) {
            i64 acc = 0;
            for (int c = 0; c < N; c++) acc += S.row[t][c] * v[c];
            if (acc) die("lattice: basis vector not in F");
        }
    }
    return L;
}
