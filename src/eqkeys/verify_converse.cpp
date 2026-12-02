// verify_converse.cpp -- exhaustive check of the converse of Theorem 2 (equivalent keys
// of Section 4), as described in Appendix A.2.
//
//   ./verify_converse [--threads T]
//
// =============================================================================================
// WHAT IS CHECKED
// =============================================================================================
//
// Notation of the paper. For a column j, a_j in {0x0,0x1,0x2,0x3}^4 (a guess of Col_j(kappa),
// which only matters modulo K^4) and b_j in Col_j(rc5) + K^4 (a guess of Col_j(rk5)),
//
//     G_{j,a_j,b_j,0} = P_4(g) o Add_{a_j} o S~ o M~ o Add_{M~(b_j + Col_j(rc5'))} o S~,
//
// with g(x) = 0x5 . S(x), S~ and M~ the S-box layer and MixColumns on one column. We write
// k := M~(b_j + Col_j(rc5')): k runs over Col_j(rho) + K^4, rho = M(rc5 + rc5'), and
// k + k' = M~(Col_j(rk5 + rk5^g)). A relation is
//
//     G_{j,a'_j,b'_j,0} = G_{j,a_j,b_j,0} o Add_omega + eps,     omega = Col_j(w2 + w2^g).   (*)
//
// Theorem 2 says that (*) holds if (1) a'_j = a_j, (2) Col_j(rk5 + rk5^g) in Col_j(A)
// and (3) omega in Col_j(B), where A and B only depend on Col_j(kappa) = a_j and on rho. The
// converse is checked here, for each column j, on the 2^16 functions G_{j,a_j,b_j,0}:
//
//   1. two functions with distinct a_j never have the same absolute Walsh spectrum (hence are
//      never related by (*)): condition 1 is necessary;
//   2. for a fixed a_j:
//      - the linear structures of each function are exactly Col_j(B), i.e. for b'_j = b_j the
//        solutions omega of (*) are exactly Col_j(B);
//      - the classes of the relation (*) are exactly the cosets k + M~(Col_j(A));
//      - inside a class, the omega of (*) lie in Col_j(B), so that they are exactly Col_j(B).
//      Hence (*) holds iff conditions 2 and 3 hold.
//
// Method. (*) implies |W_{G'}| = |W_G| pointwise, and (*) holds iff
//     W_{G'}(u) = (-1)^{eps + <omega, u>} W_G(u)   for all u in F_2^16,
// a linear system in (omega, eps) on the support of W_G. The relation (*) is an equivalence
// relation, so the classes are built by comparing each function with one representative of each
// class having the same absolute spectrum (hash first, exact comparison then). Every relation
// found is also checked pointwise on the truth tables.
//
// Blink64a and Blink64b have the same S-box, MixColumns and round constants rc5, rc5': one run
// covers both. Memory: about 64 MB per thread.

#include "../64a/blink.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <omp.h>

namespace blink = blink64a::blink;
using blink64a::u64;

static const int N16 = 1 << 16;
static const uint16_t K[4] = {0x0, 0x7, 0x8, 0xf};          // K = <0x7, 0xf>

static int nib16(uint32_t x, int r) { return (x >> (4 * r)) & 15; }
static int class_mod_K(int x) {                             // representative in {0,1,2,3}
    for (int k : K) if ((x ^ k) < 4) return x ^ k;
    return -1;
}
static bool in_K(int x)      { return class_mod_K(x) == 0; }
static bool in_2K(int x)     { return class_mod_K(x) == 2; }
static bool in_span278(int x) { return in_K(x) || in_2K(x); }   // <0x2, 0x7, 0x8> = K u (0x2 + K)

// MixColumns on one column (row r = bits 4r..4r+3): each output nibble = XOR of the three others.
static uint16_t mixc(uint32_t w) {
    uint32_t t = w ^ (w >> 8); t ^= t >> 4;
    return (uint16_t)(w ^ ((t & 0xf) * 0x1111));
}

// Subspace of F_2^16 in row-echelon form: piv[b] has leading bit b (or is 0).
struct Sub16 {
    uint16_t piv[16] = {0};
    int dim = 0;
    bool add(uint32_t v) {
        while (v) { int b = 31 - __builtin_clz(v); if (!piv[b]) { piv[b] = (uint16_t)v; dim++; return true; } v ^= piv[b]; }
        return false;
    }
    bool contains(uint32_t v) const {
        while (v) { int b = 31 - __builtin_clz(v); if (!piv[b]) return false; v ^= piv[b]; }
        return true;
    }
};

static uint8_t G4[N16];                                     // P_4(g)
static uint16_t S16[N16];

// Truth table of G_{j,a_j,b_j,0}, with k = M~(b_j + Col_j(rc5')).
static inline int G(uint16_t aj, uint16_t k, uint32_t x) { return G4[aj ^ S16[mixc(k ^ S16[x])]]; }

static void walsh(uint16_t aj, uint16_t k, int32_t *W) {
    for (int x = 0; x < N16; x++) W[x] = 1 - 2 * G(aj, k, x);
    for (int h = 1; h < N16; h <<= 1)
        for (int i = 0; i < N16; i += h << 1)
            for (int x = i; x < i + h; x++) { int32_t u = W[x], v = W[x + h]; W[x] = u + v; W[x + h] = u - v; }
}

static uint64_t abs_hash(const int32_t *W) {                // FNV-1a of |W|
    uint64_t h = 1469598103934665603ULL;
    for (int u = 0; u < N16; u++) { h ^= (uint32_t)abs(W[u]); h *= 1099511628211ULL; }
    return h;
}
static bool same_abs(const int32_t *Wa, const int32_t *Wb) {
    for (int u = 0; u < N16; u++) if (abs(Wa[u]) != abs(Wb[u])) return false;
    return true;
}

// Linear structures of f = orthogonal of the direction space V of the affine hull of supp(W_f).
// Returns true iff they are exactly the subspace B.
static bool linear_structures_equal(const int32_t *W, const Sub16 &B) {
    Sub16 V;
    int w0 = -1;
    for (int u = 0; u < N16 && V.dim < 16; u++) {
        if (!W[u]) continue;
        if (w0 < 0) w0 = u; else V.add(u ^ w0);
    }
    if (16 - V.dim != B.dim) return false;
    for (int b = 0; b < 16; b++)
        if (B.piv[b]) for (int c = 0; c < 16; c++)
            if (V.piv[c] && __builtin_parity(B.piv[b] & V.piv[c])) return false;
    return true;
}

// If W_b(u) = (-1)^{eps + <omega,u>} W_a(u) for all u, returns true and one solution.
static bool related(const int32_t *Wa, const int32_t *Wb, uint32_t &omega, int &eps) {
    uint32_t piv[16] = {0};                                 // rows (u ^ u0) | rhs << 16
    int u0 = -1, s0 = 0;
    for (int u = 0; u < N16; u++) {
        if (Wa[u] != Wb[u] && Wa[u] != -Wb[u]) return false;
        if (!Wa[u]) continue;
        const int s = Wa[u] != Wb[u];
        if (u0 < 0) { u0 = u; s0 = s; continue; }
        uint32_t row = (uint32_t)(u ^ u0) | ((uint32_t)(s ^ s0) << 16);
        while (row & 0xffff) {
            int b = 31 - __builtin_clz(row & 0xffff);
            if (!piv[b]) { piv[b] = row; break; }
            row ^= piv[b];
        }
        if (row == (1u << 16)) return false;                // 0 = 1
    }
    omega = 0;                                              // free bits set to 0
    for (int b = 0; b < 16; b++)
        if (piv[b] && ((piv[b] >> 16) ^ __builtin_parity(piv[b] & omega & ((1u << b) - 1)))) omega |= 1u << b;
    eps = u0 < 0 ? 0 : s0 ^ __builtin_parity(omega & (uint32_t)u0);
    return true;
}

// Col_j(A) mapped by M~ (the key differences k + k' allowed by condition 2) and Col_j(B), for
// the guess a_j of Col_j(kappa) and the column rc of rho (row r of the column = nibble 4r + j).
static void predicted(uint16_t aj, uint16_t rc, Sub16 &MA, Sub16 &B) {
    for (int r = 0; r < 4; r++) {
        if (in_span278(nib16(aj, r)))                       // A: K at this position
            for (int k : {0x7, 0x8}) MA.add(mixc((uint32_t)k << (4 * r)));
        bool others_K = true, others_2K = true;             // Col*_p(kappa)
        for (int i = 0; i < 4; i++) if (i != r) { others_K &= in_K(nib16(aj, i)); others_2K &= in_2K(nib16(aj, i)); }
        int gens = 0;                                       // B at this position
        if (others_K || (others_2K && in_K(nib16(rc, r)))) gens = 0x7 | 0x8 << 4;
        else if (others_2K && in_2K(nib16(rc, r)))        gens = 0x1 | 0x2 << 4 | 0x4 << 8 | 0x8 << 12;
        for (int q = 0; q < 4; q++) if ((gens >> (4 * q)) & 15) B.add((uint32_t)((gens >> (4 * q)) & 15) << (4 * r));
    }
}

struct Counts {
    long ls_ok = 0, ls_bad = 0;               // functions whose linear structures are / are not Col_j(B)
    long classes = 0, classes_bad = 0;        // classes of (*) for a fixed a_j; not k + M~(Col_j(A))
    long relations = 0, omega_bad = 0;        // relations to the class representative; omega not in Col_j(B)
    long pointwise_bad = 0;                   // relations failing the pointwise check
    long cross_buckets = 0, cross_equal = 0, cross_related = 0;   // distinct a_j
};

int main(int argc, char **argv) {
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--threads") && i + 1 < argc) omp_set_num_threads(atoi(argv[++i]));
        else { printf("Usage: ./verify_converse [--threads T]\n"); return strcmp(argv[i], "--help") ? 1 : 0; }
    }
    blink::init();
    for (int x = 0; x < N16; x++) S16[x] = blink::S16[x];
    int g[16];
    for (int y = 0; y < 16; y++) g[y] = __builtin_parity(0x5 & blink::SB[y]);
    for (int x = 0; x < N16; x++) G4[x] = (uint8_t)(g[x & 15] ^ g[(x >> 4) & 15] ^ g[(x >> 8) & 15] ^ g[x >> 12]);

    // Facts used by the reduction to 2^16 functions per column.
    bool facts = true;
    for (int y = 0; y < 16; y++) facts &= blink::SB[blink::SB[y]] == y;                 // S involution
    for (int x = 0; x < N16; x++) facts &= mixc(mixc(x)) == x;                         // M~ involution
    for (int k : K) for (int y = 0; y < 16; y++) facts &= (g[y ^ k] ^ g[y]) == (g[k] ^ g[0]);  // K in LS(g)
    for (int y = 0; y < 16; y++) facts &= class_mod_K(y) >= 0;                          // {0,1,2,3} transversal
    if (!facts) { printf("ERROR: S, M~, g or K do not have the expected properties\n"); return 1; }

    const u64 rho = blink::M(blink::RC[4] ^ blink::RCP[4]);     // rho = M(rc5 + rc5')
    printf("Converse of Theorem 2: 4 columns x 2^16 functions G_{j,a_j,b_j,0}\n");
    printf("(a_j in {0,1,2,3}^4, b_j in Col_j(rc5) + K^4; %d threads)\n\n", omp_get_max_threads());

    bool all_ok = true;
    for (int j = 0; j < 4; j++) {
        uint16_t rc = 0;                                    // Col_j(rho), row r = nibble 4r + j
        for (int r = 0; r < 4; r++) rc |= (uint16_t)(((rho >> (4 * (4 * r + j))) & 15) << (4 * r));
        std::vector<uint16_t> ks, ajs;
        for (int e = 0; e < 256; e++) {
            ks.push_back(rc ^ K[e & 3] ^ K[(e >> 2) & 3] << 4 ^ K[(e >> 4) & 3] << 8 ^ K[e >> 6] << 12);
            ajs.push_back((uint16_t)((e & 3) | ((e >> 2) & 3) << 4 | ((e >> 4) & 3) << 8 | (e >> 6) << 12));
        }
        std::vector<uint64_t> sig(N16);                     // abs-spectrum hash of (a_j index, k index)
        Counts C;

#pragma omp parallel
        {
            std::vector<int32_t> W((size_t)256 * N16);
            Counts c;
#pragma omp for schedule(dynamic, 1)
            for (int ti = 0; ti < 256; ti++) {
                const uint16_t aj = ajs[ti];
                Sub16 MA, B;
                predicted(aj, rc, MA, B);
                for (int ki = 0; ki < 256; ki++) {
                    int32_t *Wk = &W[(size_t)ki * N16];
                    walsh(aj, ks[ki], Wk);
                    sig[ti * 256 + ki] = abs_hash(Wk);
                    if (linear_structures_equal(Wk, B)) c.ls_ok++; else c.ls_bad++;
                }
                // Classes of (*): compare each function with the representatives of same |W|.
                std::vector<int> rep, cls(256);
                std::vector<std::vector<int>> members;
                for (int ki = 0; ki < 256; ki++) {
                    const int32_t *Wk = &W[(size_t)ki * N16];
                    int found = -1;
                    for (size_t r = 0; r < rep.size() && found < 0; r++) {
                        if (sig[ti * 256 + rep[r]] != sig[ti * 256 + ki]) continue;
                        uint32_t omega; int eps;
                        if (!related(&W[(size_t)rep[r] * N16], Wk, omega, eps)) continue;
                        found = (int)r;
                        c.relations++;
                        if (!B.contains(omega)) c.omega_bad++;
                        for (int x = 0; x < N16; x++)
                            if (G(aj, ks[ki], x) != (G(aj, ks[rep[r]], x ^ omega) ^ eps)) { c.pointwise_bad++; break; }
                    }
                    if (found < 0) { found = (int)rep.size(); rep.push_back(ki); members.emplace_back(); }
                    cls[ki] = found;
                    members[found].push_back(ki);
                }
                for (size_t r = 0; r < rep.size(); r++) {
                    bool ok = members[r].size() == (1u << MA.dim);
                    for (int ki : members[r]) ok &= MA.contains(ks[ki] ^ ks[rep[r]]);
                    c.classes++;
                    if (!ok) c.classes_bad++;
                }
            }
#pragma omp critical
            {
                C.ls_ok += c.ls_ok; C.ls_bad += c.ls_bad; C.classes += c.classes; C.classes_bad += c.classes_bad;
                C.relations += c.relations; C.omega_bad += c.omega_bad; C.pointwise_bad += c.pointwise_bad;
            }
        }

        // Distinct a_j: buckets of equal hash holding two a_j, then exact comparison.
        std::unordered_map<uint64_t, std::vector<int>> buckets;
        for (int f = 0; f < N16; f++) buckets[sig[f]].push_back(f);
        std::vector<int32_t> Wa(N16), Wb(N16);
        for (const auto &kv : buckets) {
            const std::vector<int> &b = kv.second;
            bool two = false;
            for (int f : b) two |= (f >> 8) != (b[0] >> 8);
            if (!two) continue;
            C.cross_buckets++;
            for (size_t p = 0; p < b.size(); p++)
                for (size_t q = p + 1; q < b.size(); q++) {
                    if ((b[p] >> 8) == (b[q] >> 8)) continue;
                    walsh(ajs[b[p] >> 8], ks[b[p] & 255], Wa.data());
                    walsh(ajs[b[q] >> 8], ks[b[q] & 255], Wb.data());
                    if (!same_abs(Wa.data(), Wb.data())) continue;
                    C.cross_equal++;
                    uint32_t omega; int eps;
                    if (related(Wa.data(), Wb.data(), omega, eps)) C.cross_related++;
                }
        }

        const bool ok = !C.ls_bad && !C.classes_bad && !C.omega_bad && !C.pointwise_bad && !C.cross_equal;
        all_ok &= ok;
        printf("Column %d: Col_%d(rho) = 0x%04x, nibbles modulo K: (%d, %d, %d, %d)\n", j, j, rc,
               class_mod_K(nib16(rc, 0)), class_mod_K(nib16(rc, 1)), class_mod_K(nib16(rc, 2)), class_mod_K(nib16(rc, 3)));
        printf("  1. pairs with distinct a_j and the same absolute Walsh spectrum: %ld"
               " (hash collisions examined: %ld; related: %ld)\n", C.cross_equal, C.cross_buckets, C.cross_related);
        printf("  2. linear structures = Col_j(B): %ld of %ld functions\n", C.ls_ok, C.ls_ok + C.ls_bad);
        printf("     classes of (*) = k + M~(Col_j(A)): %ld of %ld classes\n", C.classes - C.classes_bad, C.classes);
        printf("     relations with omega in Col_j(B): %ld of %ld; pointwise check failed: %ld\n",
               C.relations - C.omega_bad, C.relations, C.pointwise_bad);
        printf("  -> %s\n\n", ok ? "OK" : "FAILED");
        fflush(stdout);
    }
    printf("Converse of Theorem 2: %s\n", all_ok ? "VERIFIED for the 4 columns" : "FAILED");
    return all_ok ? 0 : 1;
}
