// Generation of classes of connected flats by canonical augmentation (McKay 1998), adding one queen at a time.
#pragma once
#include <unordered_set>
#include "core.hpp"

struct U128Hash {
    size_t operator()(u128 x) const {
        uint64_t a = (uint64_t)x, b = (uint64_t)(x >> 64);
        a ^= b * 0x9E3779B97F4A7C15ull;
        a ^= a >> 29; a *= 0xBF58476D1CE4E5B9ull; a ^= a >> 32;
        return (size_t)a;
    }
};

struct ClassRec {
    Flat rep;      // canonical representative
    int naut;      // stabiliser order in S_k x V
    int codim;
};

// non-cut vertices of the link graph (as a bitmask)
inline uint32_t noncut_mask(const Flat& F) {
    int k = F.k;
    uint32_t adj[KMAX];
    for (int i = 0; i < k; i++) adj[i] = link_mask(F, i);
    uint32_t res = 0, all = (1u << k) - 1;
    for (int v = 0; v < k; v++) {
        uint32_t rest = all & ~(1u << v);
        if (!rest) { res |= 1u << v; continue; }
        int s = __builtin_ctz(rest);
        uint32_t comp = 1u << s, fr = comp;
        while (fr) {
            int u = __builtin_ctz(fr);
            fr &= fr - 1;
            uint32_t nb = adj[u] & rest & ~comp;
            comp |= nb; fr |= nb;
        }
        if (comp == rest) res |= 1u << v;
    }
    return res;
}

struct GenStats {
    long long candidates = 0, closed = 0, canon_calls = 0, accepted = 0;
};

// Children of one parent class (k-1 queens) that are accepted by the canonical-deletion test.
template <class Emit>
inline void children(const Flat& P, GenStats& st, Emit emit) {
    int k = P.k + 1, nq = P.k;
    // blocks per form: representative labels, plus "none"
    std::vector<int> opts[4];
    for (int f = 0; f < 4; f++) {
        for (int i = 0; i < nq; i++) if (P.lab[f][i] == i) opts[f].push_back(i);
        opts[f].push_back(-1);
    }
    std::unordered_set<u128, U128Hash> seen;
    size_t n0 = opts[0].size(), n1 = opts[1].size(), n2 = opts[2].size(), n3 = opts[3].size();
    for (size_t a = 0; a < n0; a++)
        for (size_t b = 0; b < n1; b++)
            for (size_t c = 0; c < n2; c++)
                for (size_t d = 0; d < n3; d++) {
                    int ch[4] = {opts[0][a], opts[1][b], opts[2][c], opts[3][d]};
                    if (ch[0] < 0 && ch[1] < 0 && ch[2] < 0 && ch[3] < 0) continue;  // disconnected
                    st.candidates++;
                    Flat F;
                    F.init_free(k);
                    for (int f = 0; f < 4; f++) {
                        for (int i = 0; i < nq; i++) F.lab[f][i] = P.lab[f][i];
                        F.lab[f][nq] = (uint8_t)(ch[f] < 0 ? nq : ch[f]);
                    }
                    // F must be closed: its closure adds nothing
                    Flat G = flat_from_span(F.span(), k);
                    if (G.key() != F.key()) continue;
                    st.closed++;
                    st.canon_calls++;
                    CanonResult R = canonical(F, true);
                    uint32_t nc = noncut_mask(F);
                    const auto& lam0 = R.leaves[0].second;
                    int mstar = -1;
                    for (int v = 0; v < k; v++) if (nc >> v & 1) mstar = std::max(mstar, (int)lam0[v]);
                    // new queen's orbit includes its twins (explored leaves fix the order inside twin classes)
                    uint32_t tw = 0;
                    for (int v = 0; v < k; v++) {
                        bool same = true;
                        for (int f = 0; f < 4; f++) same &= F.lab[f][v] == F.lab[f][nq];
                        if (same) tw |= 1u << v;
                    }
                    bool ok = false;
                    for (auto& L : R.leaves) {
                        for (int v = 0; v < k && !ok; v++) if ((tw >> v & 1) && L.second[v] == mstar) ok = true;
                        if (ok) break;
                    }
                    if (!ok) continue;
                    if (!seen.insert(R.code).second) continue;
                    st.accepted++;
                    emit(R);
                }
}
