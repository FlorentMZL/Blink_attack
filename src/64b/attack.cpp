// Full master-key recovery attack on Blink64b (see attack.hpp for the roles of Oracle, Hint
// and Judge, and for the differences with ../64a; they are marked "Blink64b" below).
//
// The attack, for one key (function run_key at the end of the file):
//   Section 4   : integral sums over 4-dimensional tweak cubes; a 4-list Schroeppel-Shamir
//                 search gives rk4 (mod K), rk5 and w2 up to equivalence classes, hence the
//                 observable G(E~) up to a constant;
//   Section 5.1 : Col_j(w1) up to V_4 = {(t, t, t, t)}, for each column j;
//   Section 5.2 : a short list of candidates for (Col_j(w1), Col_j(rk1)) per column;
//   Section 6   : tweak collisions (h1(v) in U) give 45 linear equations each on the window
//                 coordinates of h1; with the previous sections they determine h1 up to the
//                 invisible directions (Blink64b);
//   Section 7   : a differential on the tweaks recovers rk2 and removes wrong candidates;
//   final step  : exhaustive search on the affine space of master keys that remains.
//
// Conventions:
//   - key blocks k[0..6] = w1, w2, rk1, rk2, rk3, rk4, rk5; master-key bit b is bit (b & 63)
//     of block (b >> 6);
//   - nibble n of a state = bits 4n..4n+3; the state is a 4x4 array whose row r holds the
//     nibbles 4r..4r+3, so column j holds the nibbles j, j+4, j+8, j+12; col16(x, j) packs
//     that column into 16 bits (row r in bits 4r..4r+3);
//   - K = {0x0, 0x7, 0x8, 0xf} = <0x7, 0x8>, the weak-key subspace of F_2^4.
#include "attack.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <bitset>
#include <cstdio>
#include <unordered_map>
#include <atomic>
#include <memory>
#include <mutex>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace blink64b {

using namespace blink;
typedef std::array<u64, TAU> H1Mat;  // h1 (or a direction of h1) by columns: 64 x 128 bits
typedef std::bitset<256> Msk;        // combination of unknowns of Section 6.2
static inline int ctz128(u128 x) { u64 lo = (u64)x; return lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll((u64)(x >> 64)); }

// =====================================================================================
// Tables and small helpers
// =====================================================================================
namespace att {
u8 G16[65536];  // G on one column: G16[y] = g(y0) + g(y1) + g(y2) + g(y3)
u8 CLS[16];     // CLS[x] = smallest element of x + K (canonical representative mod K)
const u8 KEL[4] = {0x0, 0x7, 0x8, 0xf};  // the elements of K

static u64 H1_OF_BIT[448][TAU], H2_OF_BIT[448][TAU];  // columns of h1 / h2 for the key e_b
std::vector<int> WIN;              // master-key bits that h1 depends on (191 window coordinates)
static std::vector<int> WIN_FREE;  // window bits in rk2: plain unknowns of Section 6.2
                                   // (Blink64b: rk3 is handled through rc3' + <0x7, 0x8>, and rk4
                                   // through its representative rk4g of Section 4 + <0x7, 0x8>)
static std::vector<u64> U_BASIS;   // basis of U (Proposition 8), 19 vectors
static std::vector<u64> U_FORMS;   // 45 linear forms whose common kernel is U
static u64 RC5_DIFF, RHO;          // rc5 + rc5' and rho = M(rc5 + rc5')
static u8 IN_K[16];                // IN_K[x]  = 1 iff x is in K
static u8 IN_K2[16];               // IN_K2[x] = 1 iff x is in <0x2, 0x7, 0x8> = K u (0x2 + K)

int gfun(int x) { return par(0x5 & SB[x & 15]); }  // g(x) = <0x5, S(x)>
int ffun(int x) { return par(0x5 & x); }           // f(x) = <0x5, x>
u16 col16(u64 x, int j) {
    return (u16)(((x >> (4 * j)) & 15) | ((x >> (16 + 4 * j)) & 15) << 4 | ((x >> (32 + 4 * j)) & 15) << 8 |
                 ((x >> (48 + 4 * j)) & 15) << 12);
}
static u64 uncol16(u16 c, int j) {  // inverse of col16 (other columns set to 0)
    u64 x = 0;
    for (int r = 0; r < 4; r++) x |= (u64)((c >> (4 * r)) & 15) << (16 * r + 4 * j);
    return x;
}
u16 M16(u16 y) {  // MixColumns on one column: each nibble becomes the sum of the three others
    u16 t = (u16)((y ^ (y >> 4) ^ (y >> 8) ^ (y >> 12)) & 15);
    return (u16)(y ^ (t * 0x1111));
}
static inline int col_nib(u16 c, int r) { return (c >> (4 * r)) & 15; }
static inline u16 col_setnib(u16 c, int r, int v) { return (u16)((c & ~(0xF << (4 * r))) | ((v & 15) << (4 * r))); }

// G_{j,a,b,c}(y) of Section 4, evaluated on column j of the ciphertext:
//   a = Col_j(kappa) mod K with kappa = Pi(M(rk4 + rc4')), b = Col_j(rk5 + rc5'), c = Col_j(w2).
static inline int G_col(u16 y, u16 a, u16 b, u16 c) { return G16[S16[M16(S16[y ^ c]) ^ b] ^ a]; }

// Equivalence classes of column j for a guess a = Col_j(kappa) (Theorem 2).
//   Ac[r] = 1 : nibble r of b (rk5) only matters modulo K;
//   Bc[r] = 0 : nibble r of c (w2) is fully determined; 1 : only matters modulo K;
//           2 : does not matter at all.
static void classes_col(int j, u16 a, int Ac[4], int Bc[4]) {
    for (int r = 0; r < 4; r++) {
        Ac[r] = IN_K2[col_nib(a, r)];
        int allK = 1, all2 = 1;  // the three other nibbles of a are all in K / all in 0x2 + K
        for (int s = 0; s < 4; s++)
            if (s != r) {
                if (!IN_K[col_nib(a, s)]) allK = 0;
                if (!IN_K[col_nib(a, s) ^ 2]) all2 = 0;
            }
        int rp = nib(RHO, j + 4 * r);
        Bc[r] = allK ? 1 : (all2 && IN_K[rp]) ? 1 : (all2 && IN_K[rp ^ 2]) ? 2 : 0;
    }
}
int ocls(int j, int r) { return CLS[nib(RHO, j + 4 * r)]; }

// Canonical representative of (b mod A, c mod B); a is already canonical (in {0,1,2,3}^4).
static void canon(int j, u16 a, u16 &b, u16 &c) {
    int Ac[4], Bc[4];
    classes_col(j, a, Ac, Bc);
    for (int r = 0; r < 4; r++) {
        if (Ac[r]) b = col_setnib(b, r, CLS[col_nib(b, r)]);
        if (Bc[r] == 1) c = col_setnib(c, r, CLS[col_nib(c, r)]);
        if (Bc[r] == 2) c = col_setnib(c, r, 0);
    }
}

// log2 of the size of the true list L_j (number of classes (a, b, c) for column j).
double list_size_log2(int j) {
    double tot = 0;
    for (int a = 0; a < 256; a++) {
        u16 aa = 0;
        for (int r = 0; r < 4; r++) aa = col_setnib(aa, r, (a >> (2 * r)) & 3);
        int Ac[4], Bc[4];
        classes_col(j, aa, Ac, Bc);
        double n = 1;
        for (int r = 0; r < 4; r++) n *= (Ac[r] ? 1 : 4) * (Bc[r] == 0 ? 16 : Bc[r] == 1 ? 4 : 1);
        tot += n;
    }
    return log2(tot);
}

// Observable built from one element (a_j, b_j, c_j) per column.
void obs_from_elements(Obs &o, const u16 a[4], const u16 b[4], const u16 c[4]) {
    for (int j = 0; j < 4; j++)
        for (int y = 0; y < 65536; y++) o.tab[j * 65536 + y] = (u8)G_col((u16)y, a[j], b[j], c[j]);
}
static u64 kappa_of(u64 rk4) { return Pi(M(rk4 ^ RCP[3])); }

// The canonical elements (a_j, b_j, c_j) of the true key (what Section 4 must find).
void true_elements(const Key &k, u16 a[4], u16 b[4], u16 c[4]) {
    u64 kap = kappa_of(k.k[5]);
    for (int j = 0; j < 4; j++) {
        u16 aa = col16(kap, j);
        for (int r = 0; r < 4; r++) aa = col_setnib(aa, r, CLS[col_nib(aa, r)]);
        a[j] = aa;
        b[j] = col16(k.k[6] ^ RCP[4], j);
        c[j] = col16(k.k[1], j);
        canon(j, a[j], b[j], c[j]);
    }
}

// Basis of {l in F_2^64 : <l, v> = 0 for all v in vs}.
static std::vector<u64> kernel_forms(const std::vector<u64> &vs) {
    u64 R[64];
    int n = 0;
    for (u64 v : vs)
        if (n < 64) R[n++] = v;
    int row = 0, piv[64];
    bool isp[64] = {false};
    for (int c = 0; c < 64 && row < n; c++) {
        int i = row;
        while (i < n && !((R[i] >> c) & 1)) i++;
        if (i == n) continue;
        std::swap(R[i], R[row]);
        for (int k = 0; k < n; k++)
            if (k != row && ((R[k] >> c) & 1)) R[k] ^= R[row];
        piv[row] = c;
        isp[c] = true;
        row++;
    }
    std::vector<u64> B;
    for (int f = 0; f < 64; f++)
        if (!isp[f]) {
            u64 v = 1ULL << f;
            for (int i = 0; i < row; i++)
                if ((R[i] >> f) & 1) v |= 1ULL << piv[i];
            B.push_back(v);
        }
    return B;
}

// Basis of {v in F_2^128 : <r, v> = 0 for all r in rows}.
static std::vector<u128> kernel128(std::vector<u128> R) {
    int n = (int)R.size(), row = 0, piv[128];
    bool isp[128] = {false};
    for (int c = 0; c < 128 && row < n; c++) {
        int i = row;
        while (i < n && !((R[i] >> c) & 1)) i++;
        if (i == n) continue;
        std::swap(R[i], R[row]);
        for (int k = 0; k < n; k++)
            if (k != row && ((R[k] >> c) & 1)) R[k] ^= R[row];
        piv[row] = c;
        isp[c] = true;
        row++;
    }
    std::vector<u128> B;
    for (int f = 0; f < 128; f++)
        if (!isp[f]) {
            u128 v = (u128)1 << f;
            for (int i = 0; i < row; i++)
                if ((R[i] >> f) & 1) v |= (u128)1 << piv[i];
            B.push_back(v);
        }
    return B;
}
// Rows of x -> projU(H x): 45 linear forms on F_2^128 (defined after projU).
static std::vector<u128> projU_rows(const u64 cols[TAU]);

// Echelon basis of a space of matrices (directions of h1).
struct MBasis {
    std::vector<H1Mat> v;
    std::vector<std::pair<int, int>> lead;  // (column, bit) of the leading entry of each vector
    void reduce(H1Mat &e) const {
        for (size_t k = 0; k < v.size(); k++)
            if ((e[lead[k].first] >> lead[k].second) & 1)
                for (int j = 0; j < TAU; j++) e[j] ^= v[k][j];
    }
    int add(H1Mat e) {  // returns 1 iff e was not yet in the space
        reduce(e);
        for (int j = 0; j < TAU; j++)
            if (e[j]) { v.push_back(e); lead.push_back({j, __builtin_ctzll(e[j])}); return 1; }
        return 0;
    }
    int contains(H1Mat e) const {
        reduce(e);
        for (int j = 0; j < TAU; j++) if (e[j]) return 0;
        return 1;
    }
};

// U: differences right after the injection of h1 that the observable cannot see
// (Proposition 8). Computed numerically rather than copied from the paper: a
// difference d is allowed on nibble k if the derivative of y -> g(S(y) + c) in direction d is
// constant (c = nibble of M(rc3 + rc3') where P sends nibble k), and the sum of the constants
// must equal F(Delta). Each generator carries its constant in bit 64; the constant is then
// eliminated to keep only the differences with total constant 0.
std::vector<u64> U_basis() {
    u64 c3 = M(RC[2] ^ RCP[2]);
    std::vector<u128> gens;
    for (int k = 0; k < 16; k++) {
        int c = nib(c3, PINV[k]);
        int ctr[16];  // ctr[d] = constant of the derivative minus f(d), or -1 if not constant
        for (int d = 0; d < 16; d++) {
            int e0 = -1, ok = 1;
            for (int y = 0; y < 16; y++) {
                int e = gfun(SB[y] ^ c) ^ gfun(SB[y ^ d] ^ c);
                if (e0 < 0) e0 = e; else if (e != e0) ok = 0;
            }
            ctr[d] = ok ? (e0 ^ ffun(d)) : -1;
        }
        for (int d = 1; d < 16; d++)
            if (ctr[d] >= 0) gens.push_back(((u128)ctr[d] << 64) | ((u128)d << (4 * k)));
    }
    std::vector<u128> B;  // reduced echelon basis of the generators
    auto lead = [](u128 x) { int h = 127; while (!((x >> h) & 1)) h--; return h; };
    for (u128 g : gens) {
        for (u128 b : B)
            if ((g >> lead(b)) & 1) g ^= b;
        if (g) {
            for (u128 &b : B)
                if ((b >> lead(g)) & 1) b ^= g;
            B.push_back(g);
        }
    }
    int star = -1;  // first basis vector with constant 1: used to cancel the others' constant
    for (size_t i = 0; i < B.size(); i++)
        if ((B[i] >> 64) & 1) {
            if (star < 0) star = (int)i; else B[i] ^= B[star];
        }
    std::vector<u64> U;
    for (size_t i = 0; i < B.size(); i++)
        if ((int)i != star) U.push_back((u64)B[i]);
    return U;
}
// Coordinates of x in F_2^64 / U (45 bits): zero iff x is in U.
static inline u64 projU(u64 x) {
    u64 r = 0;
    for (size_t k = 0; k < U_FORMS.size(); k++) r |= (u64)par(U_FORMS[k] & x) << k;
    return r;
}
static std::vector<u128> projU_rows(const u64 cols[TAU]) {
    std::vector<u128> rows;
    for (u64 l : U_FORMS) {
        u128 r = 0;
        for (int j = 0; j < TAU; j++) r |= (u128)par(l & cols[j]) << j;
        rows.push_back(r);
    }
    return rows;
}
}  // namespace att
using namespace att;

// =====================================================================================
// Weak keys, oracle, hints, judge
// =====================================================================================
Key random_weak_key(Rng &r) {
    Key K;
    for (int i = 0; i < 7; i++) K.k[i] = r.next();
    for (int n = 0; n < 16; n++) {
        K.k[2] = setnib(K.k[2], n, nib(RCP[0], n) ^ KEL[r.below(4)]);  // rk1 + rc1' in K
        K.k[4] = setnib(K.k[4], n, nib(RCP[2], n) ^ KEL[r.below(4)]);  // rk3 + rc3' in K
        K.k[6] = setnib(K.k[6], n, nib(RC[4], n) ^ KEL[r.below(4)]);   // rk5 + rc5  in K
    }
    return K;  // rk4 is arbitrary: WK does not constrain it
}
Oracle::Oracle(const Key &key) : key_(key) {
    hcols(key_.k, c1_, c2_);
    h1_.build(c1_);
    h2_.build(c2_);
}
int Obs::operator()(u64 c) const {
    return tab[col16(c, 0)] ^ tab[65536 + col16(c, 1)] ^ tab[131072 + col16(c, 2)] ^ tab[196608 + col16(c, 3)];
}

// The only places where the attack is given information derived from the secret key.
class Hint {
public:
    // Section 4: the right element of each list L_j.
    static void ss_elements(const Oracle &O, u16 a[4], u16 b[4], u16 c[4]) { true_elements(O.key_, a, b, c); }
    // Section 6: a uniform v != 0 of F_2^128 such that h1(v) is in U.
    static u128 collision(const Oracle &O, Rng &R) {
        std::vector<u128> pre = kernel128(projU_rows(O.c1_));
        for (;;) {
            u128 v = 0;
            for (u128 b : pre)
                if (R.next() & 1) v ^= b;
            if (v) return v;
        }
    }
    // Section 5.1, when it is skipped: Col_j(w1) itself (a representative of its coset).
    static void w1_cosets(const Oracle &O, u16 c[4]) { for (int j = 0; j < 4; j++) c[j] = col16(O.key_.k[0], j); }
    // Final search: one bit of the master key.
    static int key_bit(const Oracle &O, int b) { return kbit(O.key_.k, b); }
};

// Compares outputs with the true key; used for the statistics only.
class Judge {
public:
    // Section 4: rk4 = guess mod K, rk5 and w2 equal to the guesses modulo their classes.
    static int s1(const Oracle &O, u64 rk4g, u64 rk5g, u64 w2g, const int A[16], const int B[16]) {
        const Key &k = O.key_;
        for (int p = 0; p < 16; p++) {
            if (!IN_K[nib(rk4g ^ k.k[5], p)]) return 0;
            int d5 = nib(rk5g ^ k.k[6], p), dw = nib(w2g ^ k.k[1], p);
            if (A[p] ? !IN_K[d5] : d5 != 0) return 0;
            if (B[p] == 0 ? dw != 0 : B[p] == 1 ? !IN_K[dw] : 0) return 0;
        }
        return 1;
    }
    // Section 5.1: Col_j(w1) in w1_coset[j] + V_4 for every column.
    static int s2(const Oracle &O, const u16 w1_coset[4]) {
        for (int j = 0; j < 4; j++) {
            u16 d = col16(O.key_.k[0], j) ^ w1_coset[j];
            if (col_nib(d, 0) != col_nib(d, 1) || col_nib(d, 0) != col_nib(d, 2) || col_nib(d, 0) != col_nib(d, 3))
                return 0;
        }
        return 1;
    }
    static int col_is_true(const Oracle &O, int j, u16 w, u16 r) {
        return col16(O.key_.k[0], j) == w && col16(O.key_.k[2], j) == r;
    }
    // h1 equal to the true one up to an invisible direction (in INV)
    static int h1_is_true(const Oracle &O, const u64 c[TAU], const MBasis &INV) {
        H1Mat d;
        for (int j = 0; j < TAU; j++) d[j] = c[j] ^ O.c1_[j];
        return INV.contains(d);
    }
    static u64 rk2(const Oracle &O) { return O.key_.k[3]; }
    // Section 6.1: is h1(v) in U for the true h1 (no false positive)?
    static int h1v_in_U(const Oracle &O, u128 v) { return projU(O.h1_(v)) == 0; }
    static int w1rk1_true(const Oracle &O, u64 w1, u64 rk1) { return w1 == O.key_.k[0] && rk1 == O.key_.k[2]; }
    static int key_is_true(const Oracle &O, const u64 k[7]) {
        for (int i = 0; i < 7; i++)
            if (k[i] != O.key_.k[i]) return 0;
        return 1;
    }
};

void attack_init() {
    blink::init();
    for (int x = 0; x < 16; x++) {
        CLS[x] = 255;
        for (int i = 0; i < 4; i++) {
            int y = x ^ KEL[i];
            if (y < CLS[x]) CLS[x] = (u8)y;
        }
        IN_K[x] = (CLS[x] == 0);
        IN_K2[x] = (CLS[x] == 0 || CLS[x] == 2);
    }
    for (int y = 0; y < 65536; y++) G16[y] = (u8)(gfun(y & 15) ^ gfun((y >> 4) & 15) ^ gfun((y >> 8) & 15) ^ gfun(y >> 12));
    // h1 and h2 are linear in the master key: tabulate them on the unit vectors e_b.
    for (int b = 0; b < 448; b++) {
        u64 k[7] = {0, 0, 0, 0, 0, 0, 0};
        k[b >> 6] = 1ULL << (b & 63);
        hcols(k, H1_OF_BIT[b], H2_OF_BIT[b]);
        int nz = 0;
        for (int j = 0; j < TAU; j++)
            if (H1_OF_BIT[b][j]) nz = 1;
        if (nz) {
            WIN.push_back(b);
            int blk = b >> 6;
            if (blk == 3) WIN_FREE.push_back(b);
        }
    }
    U_BASIS = U_basis();
    U_FORMS = kernel_forms(U_BASIS);
    RC5_DIFF = RC[4] ^ RCP[4];
    RHO = M(RC5_DIFF);
}

// =====================================================================================
// Generic tools
// =====================================================================================
static int rank128(std::vector<u128> v) {
    int r = 0;
    for (int c = 127; c >= 0; c--) {
        int i = r;
        while (i < (int)v.size() && !((v[i] >> c) & 1)) i++;
        if (i == (int)v.size()) continue;
        std::swap(v[i], v[r]);
        for (size_t k = 0; k < v.size(); k++)
            if ((int)k != r && ((v[k] >> c) & 1)) v[k] ^= v[r];
        r++;
    }
    return r;
}
static double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
// The three other nibble positions of the column of position j.
static void column_mates(int j, int o[3]) {
    int c = j % 4, k = 0;
    for (int t = 0; t < 4; t++) {
        int p = 4 * t + c;
        if (p != j) o[k++] = p;
    }
}
// Plaintext whose state is z right before the addition of rk2, under (w1, rk1).
static inline u64 plain_of(u64 z, u64 w1, u64 rk1) { return S(M(Pi(S(M(z))) ^ rk1 ^ RC[0])) ^ w1; }

// =====================================================================================
// Section 4: 4-list Schroeppel-Shamir (Appendix B)
// =====================================================================================
// A list element is an ell1-bit word (one bit per tweak cube), stored on 128 bits.
struct Word128 { u64 lo, hi; };

// Finds all (i0, i1, i2, i3) with L0[i0] + L1[i1] + L2[i2] + L3[i3] = 0. For each value sigma
// of the k low bits of L0[i0] + L1[i1] (= that of L2[i2] + L3[i3]), the sums L0 + L1 with
// these low bits are put in a hash table and looked up with the sums L2 + L3.
static std::vector<std::array<int, 4>> schroeppel_shamir(const std::vector<Word128> L[4], int k) {
    const u64 mask = (1ULL << k) - 1;
    std::vector<std::array<int, 4>> sol;
    // L1 and L3 bucketed by their k low bits (linked lists head/next)
    auto bucket = [&](const std::vector<Word128> &X, std::vector<int> &head, std::vector<int> &next) {
        head.assign((size_t)1 << k, -1);
        next.assign(X.size(), -1);
        for (int i = (int)X.size() - 1; i >= 0; i--) {
            int b = (int)(X[i].lo & mask);
            next[i] = head[b];
            head[b] = i;
        }
    };
    std::vector<int> head1, next1, head3, next3;
    bucket(L[1], head1, next1);
    bucket(L[3], head3, next3);
    // open-addressing hash table, reset for each sigma by a stamp
    size_t H = 1;
    while (H < 4 * L[0].size() + 64) H <<= 1;
    std::vector<Word128> slot_val(H);
    std::vector<int> slot_i0(H), slot_i1(H);
    std::vector<u64> stamp(H, ~0ULL);
    auto slot_hash = [&](const Word128 &v) {
        return (size_t)((((v.lo >> k) ^ (v.hi * 0x9E3779B97F4A7C15ULL)) * 0xD6E8FEB86659FD93ULL) >> 17) & (H - 1);
    };
    for (u64 sigma = 0; sigma <= mask; sigma++) {
        for (size_t i0 = 0; i0 < L[0].size(); i0++)
            for (int i1 = head1[(L[0][i0].lo ^ sigma) & mask]; i1 >= 0; i1 = next1[i1]) {
                Word128 v{L[0][i0].lo ^ L[1][i1].lo, L[0][i0].hi ^ L[1][i1].hi};
                size_t p = slot_hash(v);
                while (stamp[p] == sigma) p = (p + 1) & (H - 1);
                stamp[p] = sigma; slot_val[p] = v; slot_i0[p] = (int)i0; slot_i1[p] = i1;
            }
        for (size_t i2 = 0; i2 < L[2].size(); i2++)
            for (int i3 = head3[(L[2][i2].lo ^ sigma) & mask]; i3 >= 0; i3 = next3[i3]) {
                Word128 v{L[2][i2].lo ^ L[3][i3].lo, L[2][i2].hi ^ L[3][i3].hi};
                for (size_t p = slot_hash(v); stamp[p] == sigma; p = (p + 1) & (H - 1))
                    if (slot_val[p].lo == v.lo && slot_val[p].hi == v.hi)
                        sol.push_back({slot_i0[p], slot_i1[p], (int)i2, i3});
            }
    }
    return sol;
}

// =====================================================================================
// Section 5 (Algorithms 2, 3 and 4, and the c-step)
// =====================================================================================
struct ColCand { u16 w, r; };  // a candidate for (Col_j(w1), Col_j(rk1))
struct Sec5Context {
    Oracle &O;
    const Obs &obs;
    Rng &R;
};
// Sum of the observable over a structure of 16 plaintexts under one random tweak.
static int structure_sum(Sec5Context &C, const u64 m[16]) {
    u128 t = C.R.next128();
    int s = 0;
    for (int x = 0; x < 16; x++) s ^= C.obs(C.O.enc(m[x], t));
    return s;
}
// One structure of Algorithm 2 / 3 for position j: the three other
// nibbles of the column take the values x + par3[t]. Returns 1 iff the sum is 0.
static int test_w1(Sec5Context &C, int j, const int par3[3]) {
    u64 th = C.R.next(), m[16];
    int o[3];
    column_mates(j, o);
    for (int x = 0; x < 16; x++) {
        m[x] = th;
        for (int t = 0; t < 3; t++) m[x] = setnib(m[x], o[t], x ^ par3[t]);
    }
    return structure_sum(C, m) == 0;
}
// One structure of Algorithm 4 for position j: u = guess of Col(w1) (one nibble
// per row), g = guess of the rk1 + rc1 nibbles of the three column mates, up to a common
// constant. Returns 1 iff the sum is 0.
static int test_rk1(Sec5Context &C, int j, const int u[4], const int g[3]) {
    u64 th = C.R.next(), m[16];
    int o[3];
    column_mates(j, o);
    int c = j % 4;
    for (int x = 0; x < 16; x++) {
        u64 v = th;
        v = setnib(v, j, SB[x ^ g[0] ^ g[1] ^ g[2]]);
        v = setnib(v, o[0], SB[g[1] ^ g[2]]);
        v = setnib(v, o[1], SB[g[0] ^ g[2]]);
        v = setnib(v, o[2], SB[g[0] ^ g[1]]);
        for (int k = 0; k < 4; k++) v = setnib(v, 4 * k + c, nib(v, 4 * k + c) ^ u[k]);
        m[x] = v;
    }
    return structure_sum(C, m) == 0;
}

// Section 5.1 on column cc: Col_cc(w1) in (c, a, b, 0) + V_4. Each round runs one structure
// per remaining candidate and keeps those whose sum is 0. Returns 0 if no candidate is left
// or after too many rounds. nst[0], nst[1]: structures used by the two steps.
static int w1_column(Sec5Context &C, int cc, u16 &w1_coset, int max_rounds, long nst[2]) {
    // first step (Algorithm 2): (a, b) = nibbles of rows 1, 2 relative to row 3
    std::vector<int> cands;
    for (int ab = 0; ab < 256; ab++) cands.push_back(ab);
    int rounds = 0;
    while (cands.size() > 1) {
        if (++rounds > max_rounds) return 0;
        nst[0] += (long)cands.size();
        std::vector<int> kept;
        for (int ab : cands) {
            int p3[3] = {ab >> 4, ab & 15, 0};
            if (test_w1(C, cc, p3)) kept.push_back(ab);
        }
        cands.swap(kept);
    }
    if (cands.empty()) return 0;
    int a = cands[0] >> 4, b = cands[0] & 15;
    // second step (Algorithm 3): nibble c of row 0, on position 12 + cc
    std::vector<int> cs;
    for (int c = 0; c < 16; c++) cs.push_back(c);
    rounds = 0;
    while (cs.size() > 1) {
        if (++rounds > max_rounds) return 0;
        nst[1] += (long)cs.size();
        std::vector<int> kept;
        for (int c : cs) {
            int p3[3] = {c, a, b};
            if (test_w1(C, 12 + cc, p3)) kept.push_back(c);
        }
        cs.swap(kept);
    }
    if (cs.empty()) return 0;
    w1_coset = 0;
    w1_coset = col_setnib(w1_coset, 0, cs[0]);
    w1_coset = col_setnib(w1_coset, 1, a);
    w1_coset = col_setnib(w1_coset, 2, b);
    return 1;
}

// Does the surviving set pass[a][b] contain a full coset of <0xf> x <0xf>?
static int contains_coset(const u8 pass[16][16]) {
    for (int a = 0; a < 16; a++)
        for (int b = 0; b < 16; b++)
            if (pass[a][b] && pass[a ^ 15][b] && pass[a][b ^ 15] && pass[a ^ 15][b ^ 15]) return 1;
    return 0;
}

// Section 5.2 on the column of position j1 (j1 = 0, 1, 6, 7 for columns 0, 1, 2, 3).
//   t      : V_4 offset, Col(w1) = w1_coset + (t, t, t, t);
//   (a, b) : rk1 + rc1 nibbles of the column mates o[0], o[1] of j1, relative to o[2].
// pass[t][a][b] = 1 iff the guess survives ell2 structures. Rule of the paper: keep t iff
// both pass[t] and pass[t ^ 0xf] contain a coset of <0xf> x <0xf>. For columns 1 and 3
// (j1 = 1, 7) the c-step then attacks j2 = o[2] (13, 15) to filter the difference
// rk1 + rc1 between j1 and j2, which the test only sees modulo 0xf: as in the paper, it tests
// c in <0x1, 0x2, 0x4>, one representative per coset of <0xf>. The candidates listed in `out` are all (t, rk1 column) with
// rk1 + rc1' in K^4 (WK) that pass these filters.
static void rk1_column(Sec5Context &C, int j1, u16 w1_coset, int ell2, std::vector<ColCand> &out) {
    static thread_local u8 pass[16][16][16];
    static thread_local u16 cstep_mask[16][16][16];  // bit g set iff difference g survives the c-step
    static thread_local u8 cstep_done[16][16][16];
    for (int t = 0; t < 16; t++) {
        int u[4];
        for (int k = 0; k < 4; k++) u[k] = col_nib(w1_coset, k) ^ t;
        for (int a = 0; a < 16; a++)
            for (int b = 0; b < 16; b++) {
                int g[3] = {a, b, 0}, ok = 1;
                for (int i = 0; i < ell2 && ok; i++)
                    if (!test_rk1(C, j1, u, g)) ok = 0;
                pass[t][a][b] = (u8)ok;
            }
    }
    int good[16], keep[16];
    for (int t = 0; t < 16; t++) good[t] = contains_coset(pass[t]);
    for (int t = 0; t < 16; t++) keep[t] = good[t] && good[t ^ 15];
    int o1[3];
    column_mates(j1, o1);
    int paired = (j1 == 1 || j1 == 7), j2 = o1[2];
    if (paired) {  // c-step, once per (t, a mod 0xf, b mod 0xf)
        memset(cstep_done, 0, sizeof(cstep_done));
        int o2[3];
        column_mates(j2, o2);
        for (int t = 0; t < 16; t++)
            if (keep[t])
                for (int a = 0; a < 16; a++)
                    for (int b = 0; b < 16; b++)
                        if (pass[t][a][b]) {
                            int ra = std::min(a, a ^ 15), rb = std::min(b, b ^ 15);
                            if (cstep_done[t][ra][rb]) continue;
                            cstep_done[t][ra][rb] = 1;
                            int u[4];
                            for (int k = 0; k < 4; k++) u[k] = col_nib(w1_coset, k) ^ t;
                            u16 msk = 0;
                            for (int gj = 0; gj < 8; gj++) {  // gj = (rk1 + rc1)[j1] - (rk1 + rc1)[j2] mod 0xf
                                int g[3];
                                for (int k = 0; k < 3; k++) {
                                    int p = o2[k];
                                    g[k] = p == j1 ? gj : p == o1[0] ? a : b;
                                }
                                int ok = 1;
                                for (int i = 0; i < ell2 && ok; i++)
                                    if (!test_rk1(C, j2, u, g)) ok = 0;
                                if (ok) msk |= (u16)((1u << gj) | (1u << (gj ^ 15)));
                            }
                            cstep_mask[t][ra][rb] = msk;
                        }
    }
    int cc = j1 % 4;
    out.clear();
    for (int t = 0; t < 16; t++)
        if (keep[t])
            for (int m = 0; m < 256; m++) {  // m: element of K chosen for each of the 4 rows
                ColCand A;
                A.w = 0;
                A.r = 0;
                int rk1rc1[16] = {0};
                for (int k = 0; k < 4; k++) {
                    int p = 4 * k + cc;
                    A.w = col_setnib(A.w, k, col_nib(w1_coset, k) ^ t);
                    int rk = nib(RCP[0], p) ^ KEL[(m >> (2 * k)) & 3];  // rk1 + rc1' in K (WK)
                    A.r = col_setnib(A.r, k, rk);
                    rk1rc1[p] = rk ^ nib(RC[0], p);
                }
                int a = rk1rc1[o1[0]] ^ rk1rc1[o1[2]], b = rk1rc1[o1[1]] ^ rk1rc1[o1[2]];
                if (!pass[t][a][b]) continue;
                if (paired) {
                    int ra = std::min(a, a ^ 15), rb = std::min(b, b ^ 15);
                    if (!((cstep_mask[t][ra][rb] >> (rk1rc1[j1] ^ rk1rc1[j2])) & 1)) continue;
                }
                out.push_back(A);
            }
}

// =====================================================================================
// Section 6.2: linear system on the window coordinates of h1
// =====================================================================================
// Syndrome of a set of master-key bits = the 45 bits projU(h1(v)) for each collision v,
// concatenated. The true key has total syndrome 0.
constexpr int SYN_WORDS = 12;  // up to 17 collisions of 45 bits
constexpr int MAX_UNKNOWNS = 256;
struct Syndrome { u64 w[SYN_WORDS]; };
static inline void syn_xor(Syndrome &a, const Syndrome &b) { for (int i = 0; i < SYN_WORDS; i++) a.w[i] ^= b.w[i]; }
static inline int syn_nonzero(const Syndrome &a) { for (int i = 0; i < SYN_WORDS; i++) if (a.w[i]) return 1; return 0; }
static inline int syn_bit(const Syndrome &a, int b) { return (a.w[b >> 6] >> (b & 63)) & 1; }
static inline int syn_lead(const Syndrome &a) {
    for (int i = SYN_WORDS - 1; i >= 0; i--)
        if (a.w[i]) return 64 * i + 63 - __builtin_clzll(a.w[i]);
    return -1;
}

// Unknowns: the window bits of rk2, and one generator per free direction of rk3 (rk3 + rc3' in
// K^16: Blink64b has window bits linked by WK there), of rk4 (known modulo K^16 after Section 4,
// which links window bits of two nibbles) and of the classes of rk5 (A) and w2 (B) found in
// Section 4. w1 and rk1 are not unknowns: they are handled through
// the per-column candidates of Section 5.2.
struct CollisionSystem {
    std::vector<std::vector<int>> unknowns;  // each unknown = a set of master-key bits flipped together
    std::vector<Syndrome> bit_syn;           // syndrome of each master-key bit (0 outside the window)
    // echelon form of the unknowns' syndromes: pivot bit, reduced syndrome, combination of unknowns
    std::vector<Syndrome> col; std::vector<Msk> comb; std::vector<int> piv;
    std::vector<Msk> kernel;  // combinations of unknowns with syndrome 0 (undetermined directions)

    void syn_of_bit(int b, const std::vector<u128> &coll, Syndrome &s) const {
        memset(&s, 0, sizeof s);
        for (size_t c = 0; c < coll.size(); c++) {
            u64 h = 0;  // h1(v) for the key e_b
            for (u128 x = coll[c]; x; x &= x - 1) h ^= H1_OF_BIT[b][ctz128(x)];
            u64 p = projU(h);
            int off = 45 * (int)c;
            for (int i = 0; i < 45; i++)
                if ((p >> i) & 1) s.w[(off + i) >> 6] |= 1ULL << ((off + i) & 63);
        }
    }
    void build(const std::vector<u128> &coll, const int A[16], const int B[16]) {
        bit_syn.assign(448, Syndrome());
        for (auto &s : bit_syn) memset(&s, 0, sizeof s);
        for (int b : WIN) syn_of_bit(b, coll, bit_syn[b]);
        auto inwin = [&](int b) { return std::find(WIN.begin(), WIN.end(), b) != WIN.end(); };
        unknowns.clear();
        for (int b : WIN_FREE) unknowns.push_back({b});
        auto add_generator = [&](int blk, int p, int g) {  // nibble p of block blk += g (window bits only)
            std::vector<int> v;
            for (int t = 0; t < 4; t++)
                if ((g >> t) & 1) {
                    int b = 64 * blk + 4 * p + t;
                    if (inwin(b)) v.push_back(b);
                }
            if (!v.empty()) unknowns.push_back(v);
        };
        for (int p = 0; p < 16; p++) {
            add_generator(4, p, KEL[1]); add_generator(4, p, KEL[2]);                     // rk3 + rc3' in K
            add_generator(5, p, KEL[1]); add_generator(5, p, KEL[2]);                     // rk4 mod K
            if (A[p]) { add_generator(6, p, KEL[1]); add_generator(6, p, KEL[2]); }       // rk5 mod K
            if (B[p] == 1) { add_generator(1, p, KEL[1]); add_generator(1, p, KEL[2]); }  // w2 mod K
            if (B[p] == 2) for (int t = 0; t < 4; t++) add_generator(1, p, 1 << t);       // w2 free
        }
        if ((int)unknowns.size() > MAX_UNKNOWNS) { fprintf(stderr, "too many unknowns in Section 6.2\n"); abort(); }
        col.clear(); comb.clear(); piv.clear(); kernel.clear();
        for (size_t t = 0; t < unknowns.size(); t++) {
            Syndrome cur;
            memset(&cur, 0, sizeof cur);
            for (int b : unknowns[t]) syn_xor(cur, bit_syn[b]);
            Msk cm;
            cm.set(t);
            for (size_t p = 0; p < piv.size(); p++)
                if (syn_bit(cur, piv[p])) { syn_xor(cur, col[p]); cm ^= comb[p]; }
            if (!syn_nonzero(cur)) { kernel.push_back(cm); continue; }
            piv.push_back(syn_lead(cur)); col.push_back(cur); comb.push_back(cm);
        }
    }
    void syn_bits(const std::vector<int> &bits, Syndrome &s) const {
        memset(&s, 0, sizeof s);
        for (int b : bits) syn_xor(s, bit_syn[b]);
    }
    // Reduces T by the pivots; x accumulates the combination of unknowns that was used.
    void reduce(Syndrome &T, Msk &x) const {
        for (size_t p = 0; p < piv.size(); p++)
            if (syn_bit(T, piv[p])) { syn_xor(T, col[p]); x ^= comb[p]; }
    }
    // Effect on h1 (128 columns) of a combination x of unknowns.
    void effect(const Msk &x, u64 e[TAU]) const {
        for (size_t v = 0; v < unknowns.size(); v++)
            if (x.test(v))
                for (int b : unknowns[v])
                    for (int j = 0; j < TAU; j++) e[j] ^= H1_OF_BIT[b][j];
    }
    // Directions in which h1 is still undetermined (empty basis if h1 is determined).
    MBasis ambiguity() const {
        MBasis amb;
        for (const Msk &kv : kernel) {
            H1Mat e{};
            effect(kv, e.data());
            amb.add(e);
        }
        return amb;
    }
};

// Blink64b: splits span(amb) into INV (directions e with e(v) in U for every v: no collision
// can ever determine them) and VIS (a complement: directions that more collisions can fix).
static void split_ambiguity(const MBasis &amb, MBasis &INV, std::vector<H1Mat> &VIS) {
    INV = MBasis();
    VIS.clear();
    struct Row { H1Mat img; Msk cm; };  // image (projU of each column) and combination of amb vectors
    std::vector<Row> piv;
    std::vector<std::pair<int, int>> pl;
    for (size_t k = 0; k < amb.v.size(); k++) {
        Row r;
        for (int j = 0; j < TAU; j++) r.img[j] = projU(amb.v[k][j]);
        r.cm.reset();
        r.cm.set(k);
        for (size_t p = 0; p < piv.size(); p++)
            if ((r.img[pl[p].first] >> pl[p].second) & 1) {
                for (int j = 0; j < TAU; j++) r.img[j] ^= piv[p].img[j];
                r.cm ^= piv[p].cm;
            }
        int lj = -1;
        for (int j = 0; j < TAU && lj < 0; j++) if (r.img[j]) lj = j;
        if (lj >= 0) {  // new independent image: visible direction
            piv.push_back(r);
            pl.push_back({lj, __builtin_ctzll(r.img[lj])});
            VIS.push_back(amb.v[k]);
        } else {        // zero image: the combination is invisible
            H1Mat e{};
            for (size_t i = 0; i < amb.v.size(); i++)
                if (r.cm.test(i)) for (int j = 0; j < TAU; j++) e[j] ^= amb.v[i][j];
            INV.add(e);
        }
    }
}
static void push_bits64(std::vector<int> &bits, int blk, u64 v) {
    for (int i = 0; i < 64; i++)
        if ((v >> i) & 1) bits.push_back(64 * blk + i);
}

// =====================================================================================
// Section 7: u_delta drawn at random among the solutions of h1(u) in Delta + U
// =====================================================================================
struct UDeltaSolver {
    // echelon form of the columns of h1 and of the basis of U: pivot, vector, and the part of
    // the combination made of columns of h1 (that part is u)
    u64 c[64]; u128 m[64]; int piv[64], np = 0;
    std::vector<u128> ker;  // {u in F_2^128 : h1(u) in U}
    void build(const u64 cols[TAU]) {
        np = 0;
        int ncol = TAU + (int)U_BASIS.size();
        for (int j = 0; j < ncol && np < 64; j++) {
            u64 cur = j < TAU ? cols[j] : U_BASIS[j - TAU];
            u128 cm = j < TAU ? ((u128)1 << j) : 0;
            for (int p = 0; p < np; p++)
                if ((cur >> piv[p]) & 1) { cur ^= c[p]; cm ^= m[p]; }
            if (!cur) continue;
            piv[np] = 63 - __builtin_clzll(cur); c[np] = cur; m[np] = cm; np++;
        }
        ker = kernel128(projU_rows(cols));
    }
    // u such that h1(u) is in D + U (particular solution + random element of ker); 0 if none.
    int solve(u64 D, u128 &u, Rng &R) const {
        u64 cur = D;
        u128 sol = 0;
        for (int p = 0; p < np; p++)
            if ((cur >> piv[p]) & 1) { cur ^= c[p]; sol ^= m[p]; }
        if (cur) return 0;
        for (u128 k : ker)
            if (R.next() & 1) sol ^= k;
        u = sol;
        return 1;
    }
};

// =====================================================================================
// Final exhaustive search: affine system on the 448 master-key bits
// =====================================================================================
struct Equation { u64 a[7]; int rhs; };  // <a, key> = rhs
struct AffineSystem {
    std::vector<Equation> rows; std::vector<int> pivcol;  // reduced echelon form
    int add(Equation e) {  // returns 0 if e contradicts the system
        for (size_t k = 0; k < rows.size(); k++) {
            int pc = pivcol[k];
            if ((e.a[pc >> 6] >> (pc & 63)) & 1) {
                for (int w = 0; w < 7; w++) e.a[w] ^= rows[k].a[w];
                e.rhs ^= rows[k].rhs;
            }
        }
        for (int w = 0; w < 7; w++)
            if (e.a[w]) {
                int pc = 64 * w + __builtin_ctzll(e.a[w]);
                for (size_t k = 0; k < rows.size(); k++)
                    if ((rows[k].a[pc >> 6] >> (pc & 63)) & 1) {
                        for (int x = 0; x < 7; x++) rows[k].a[x] ^= e.a[x];
                        rows[k].rhs ^= e.rhs;
                    }
                rows.push_back(e);
                pivcol.push_back(pc);
                return 1;
            }
        return e.rhs == 0;
    }
};
static void eq_bit(AffineSystem &S, int b, int v, int &ok) {  // key bit b = v
    Equation e{};
    e.a[b >> 6] |= 1ULL << (b & 63);
    e.rhs = v & 1;
    if (!S.add(e)) ok = 0;
}
// nibble n of block blk in val + K: 2 equations, since the orthogonal of K is <0x3, 0x5>
static void eq_nib_K(AffineSystem &S, int blk, int n, int val, int &ok) {
    for (int f : {3, 5}) {
        Equation e{};
        for (int t = 0; t < 4; t++)
            if ((f >> t) & 1) e.a[blk] |= 1ULL << (4 * n + t);
        e.rhs = par(f & val);
        if (!S.add(e)) ok = 0;
    }
}
static void eq_nib(AffineSystem &S, int blk, int n, int val, int &ok) {  // nibble n of block blk = val
    for (int t = 0; t < 4; t++) eq_bit(S, 64 * blk + 4 * n + t, (val >> t) & 1, ok);
}

// =====================================================================================
// The attack on one key, step by step
// =====================================================================================
// What the attack has learnt so far.
struct AttackState {
    // Section 4
    u64 rk4g = 0;        // rk4, known modulo K on each nibble
    u64 rk5g = 0;        // representative of rk5 (exact where A[p] = 0, mod K where A[p] = 1)
    u64 w2g = 0;         // representative of w2 (see B[p])
    int A[16], B[16];    // classes per nibble (classes_col)
    Obs obs;             // observable G(E~), up to a constant
    // Section 5
    u16 w1_coset[4];                  // Col_j(w1) in w1_coset[j] + V_4
    std::vector<ColCand> cols[4];     // candidates for (Col_j(w1), Col_j(rk1))
    // Section 6
    struct Cand { int c[4]; H1Mat h1; };  // index of the candidate in each column, and h1
    std::vector<Cand> cand;
    MBasis inv;  // Blink64b: invisible directions of h1 (h1 is only known modulo them)
    // Section 7
    struct Cand7 { u64 w1, rk1; H1Mat h1; UDeltaSolver us; u16 rk2_set[16]; };  // rk2_set[j]: possible nibbles
    std::vector<Cand7> cand7;
};

// ---------------------------------- Section 4 ----------------------------------
// Output of Section 4 from the solution (a_j, b_j, c_j) of the 4-list problem: representatives
// of rk4, rk5, w2, their classes per nibble, and the observable. Also used when Section 4 is
// skipped (--step other than 4 and full): its output is then computed from the true elements.
static void set_section4_output(Oracle &O, const u16 ea[4], const u16 eb[4], const u16 ec[4],
                                AttackState &st, Result &res) {
    u64 kap = 0;
    st.rk5g = st.w2g = 0;
    for (int j = 0; j < 4; j++) {
        kap |= uncol16(ea[j], j);
        st.rk5g |= uncol16(eb[j], j);
        st.w2g |= uncol16(ec[j], j);
    }
    st.rk5g ^= RCP[4];
    st.rk4g = M(blink::P(kap)) ^ RCP[3];  // kappa = Pi(M(rk4 + rc4'))
    obs_from_elements(st.obs, ea, eb, ec);
    for (int j = 0; j < 4; j++) {
        int Ac[4], Bc[4];
        classes_col(j, ea[j], Ac, Bc);
        for (int r = 0; r < 4; r++) { st.A[j + 4 * r] = Ac[r]; st.B[j + 4 * r] = Bc[r]; }
    }
    double known = 32;  // rk4 mod K: 2 bits per nibble
    for (int p = 0; p < 16; p++) known += (st.A[p] ? 0 : 2) + (st.B[p] == 0 ? 4 : st.B[p] == 1 ? 2 : 0);
    res.s1_bits = known;
    res.s1_ok = Judge::s1(O, st.rk4g, st.rk5g, st.w2g, st.A, st.B);
}

static bool section4(Oracle &O, Rng &R, const Params &P, AttackState &st, Result &res) {
    double t0 = now();
    const int L1 = P.ell1, NL = 1 << P.ss_log;
    // Encrypt one plaintext under each 4-dimensional affine tweak space (not containing 0).
    // cube_cols[4 * i + j][t] = column j of the t-th ciphertext of cube i.
    std::vector<std::array<u16, 64>> cube_cols((size_t)L1 * 4);
    for (int i = 0; i < L1; i++) {
        u64 m = R.next();
        u128 off, bs[4];
        for (;;) {
            off = R.next128();
            for (int t = 0; t < 4; t++) bs[t] = R.next128();
            if (rank128({bs[0], bs[1], bs[2], bs[3]}) == 4 && rank128({bs[0], bs[1], bs[2], bs[3], off}) == 5) break;
        }
        for (int t = 0; t < 16; t++) {
            u128 tw = off;
            for (int b = 0; b < 4; b++)
                if ((t >> b) & 1) tw ^= bs[b];
            u64 c = O.enc(m, tw);
            for (int j = 0; j < 4; j++) cube_cols[4 * i + j][t] = col16(c, j);
        }
    }
    // Lists L_j: NL random canonical elements (a, b, c), the right one at a random position
    // (HELP). Each element is mapped to the ell1-bit word of its sums over the cubes.
    u16 ta[4], tb[4], tc[4];
    Hint::ss_elements(O, ta, tb, tc);
    std::vector<u16> EA[4], EB[4], EC[4];
    std::vector<Word128> LV[4];
    for (int j = 0; j < 4; j++) {
        int ipos = (int)R.below(NL);
        res.s1_listlog += list_size_log2(j) / 4;
        for (int n = 0; n < NL; n++) {
            u16 a, b, c;
            if (n == ipos) { a = ta[j]; b = tb[j]; c = tc[j]; }
            else
                do {
                    a = 0; b = 0; c = (u16)R.below(65536);
                    for (int r = 0; r < 4; r++) {
                        a = col_setnib(a, r, (int)R.below(4));
                        b = col_setnib(b, r, nib(RC5_DIFF, j + 4 * r) ^ KEL[R.below(4)]);  // rk5 + rc5' in rc5 + rc5' + K
                    }
                    canon(j, a, b, c);
                } while (a == ta[j] && b == tb[j] && c == tc[j]);
            EA[j].push_back(a); EB[j].push_back(b); EC[j].push_back(c);
            Word128 v{0, 0};
            for (int i = 0; i < L1; i++) {
                int s = 0;
                const u16 *cv = cube_cols[4 * i + j].data();
                for (int t = 0; t < 16; t++) s ^= G_col(cv[t], a, b, c);
                if (s) { if (i < 64) v.lo |= 1ULL << i; else v.hi |= 1ULL << (i - 64); }
            }
            LV[j].push_back(v);
        }
    }
    // The right key gives a zero sum over every cube: L0 + L1 + L2 + L3 = 0.
    auto sols = schroeppel_shamir(LV, P.ss_log);
    res.s1_sol = (int)sols.size();
    res.t1 = now() - t0;
    if (sols.size() != 1) return false;
    u16 ea[4], eb[4], ec[4];
    for (int j = 0; j < 4; j++) {
        int n = sols[0][j];
        ea[j] = EA[j][n]; eb[j] = EB[j][n]; ec[j] = EC[j][n];
    }
    set_section4_output(O, ea, eb, ec, st, res);
    return true;
}

// ---------------------------------- Section 5.1 ----------------------------------
static bool section5_1(Oracle &O, Rng &R, const Params &P, AttackState &st, Result &res) {
    double t0 = now();
    long q0 = O.nq;
    Sec5Context C{O, st.obs, R};
    bool ok = true;
    for (int cc = 0; cc < 4 && ok; cc++) {
        long nst[2] = {0, 0};
        if (!w1_column(C, cc, st.w1_coset[cc], P.w1_maxrounds, nst)) ok = false;
        if (cc == 0) { res.s2_fst = nst[0]; res.s2_snd = nst[1]; }
    }
    res.s2_q = O.nq - q0;
    if (ok) res.s2_ok = Judge::s2(O, st.w1_coset);
    res.t2 = now() - t0;
    return ok;
}

// ---------------------------------- Section 5.2 ----------------------------------
static bool section5_2(Oracle &O, Rng &R, const Params &P, AttackState &st, Result &res) {
    double t0 = now();
    long q0 = O.nq;
    Sec5Context C{O, st.obs, R};
    static const int J1[4] = {0, 1, 6, 7};  // attacked position for each column
    double logc = 0;
    int all_true = 1;
    for (int cc = 0; cc < 4; cc++) {
        rk1_column(C, J1[cc], st.w1_coset[cc], P.ell2, st.cols[cc]);
        res.s3_ncol[cc] = (int)st.cols[cc].size();
        logc += st.cols[cc].empty() ? 0 : log2((double)st.cols[cc].size());
        int has = 0;
        for (auto &a : st.cols[cc]) has |= Judge::col_is_true(O, cc, a.w, a.r);
        all_true &= has;
    }
    res.s3_q = O.nq - q0;
    res.s3_logc = logc;
    res.s3_ok = all_true;
    res.t3 = now() - t0;
    for (int cc = 0; cc < 4; cc++)
        if (st.cols[cc].empty()) return false;
    return true;
}

// ---------------------------------- Section 6 ----------------------------------
typedef u128 Twk;  // tweak
static inline Twk draw_tweak(Rng &R) { return R.next128(); }
#include "../common/collision_search.inc"

static bool section6(Oracle &O, Rng &R, const Params &P, AttackState &st, Result &res) {
    double t0 = now();
    long q0 = O.nq;
    // Collisions: v is accepted if the observable agrees on (m, t) and (m, t + v) for the
    // ell3 plaintexts m (the same plaintexts for all collisions).
    std::vector<u64> plains(P.ell3);
    for (auto &x : plains) x = R.next();
    // Section 6.1: real birthday search under these plaintexts (--collisions search), or
    // (default) collisions handed over by the Hint.
    std::unique_ptr<CollisionSearch> search;
    if (P.coll_search) search.reset(new CollisionSearch(O, st.obs, plains, P.coll_log, P.coll_threads, R.next()));
    std::vector<u128> coll;
    auto get_collision = [&]() {
        for (int tries = 0; tries < 64; tries++) {
            u128 v;
            if (search) { if (!search->next(v)) return 0; }
            else v = Hint::collision(O, R);  // HELP: v such that h1(v) is in U
            u128 t = R.next128();
            int ok = 1;
            for (int i = 0; i < P.ell3 && ok; i++)
                if (st.obs(O.enc(plains[i], t)) != st.obs(O.enc(plains[i], t ^ v))) ok = 0;
            if (ok) { coll.push_back(v); return 1; }
            res.s8_rej++;
        }
        return 0;
    };
    // As in the paper: start with ncoll collisions, add more until h1 is determined up to the
    // invisible directions.
    CollisionSystem SV;
    std::vector<H1Mat> vis;
    const int MAXCOLL = (64 * SYN_WORDS) / 45;
    for (int i = 0; i < P.ncoll; i++) get_collision();
    for (;;) {
        SV.build(coll, st.A, st.B);
        split_ambiguity(SV.ambiguity(), st.inv, vis);
        if (vis.empty() || (int)coll.size() >= MAXCOLL) break;
        if (!get_collision()) break;
    }
    res.s8_coll = (int)coll.size();
    if (search) res.s8_tw = (long)search->tweaks();
    res.s8_free = (int)vis.size();
    res.s8_inv = (int)st.inv.v.size();

    // Absolute syndromes. Known bits: w2, rk5 and rk4 representatives and rc3' (T0s), and the w1, rk1 bits of
    // each column candidate (col_syn). The true combination has total syndrome 0, so after
    // reduction by the pivots the residues of the four columns and of T0s must cancel; the
    // reduction also gives the values of the unknowns (col_x, x0), hence h1.
    Syndrome T0s;
    H1Mat h1_known{};  // contribution of the known bits to h1
    {
        std::vector<int> bits;
        push_bits64(bits, 1, st.w2g);
        push_bits64(bits, 6, st.rk5g);
        push_bits64(bits, 4, RCP[2]);  // rk3 = rc3' + (unknown element of K^16)
        push_bits64(bits, 5, st.rk4g);  // rk4 = rk4g + (unknown element of K^16)
        SV.syn_bits(bits, T0s);
        for (int b : bits) for (int j = 0; j < TAU; j++) h1_known[j] ^= H1_OF_BIT[b][j];
    }
    Msk x0;
    SV.reduce(T0s, x0);
    std::vector<Syndrome> col_syn[4];
    std::vector<Msk> col_x[4];
    std::vector<H1Mat> col_h1[4];
    for (int cc = 0; cc < 4; cc++)
        for (auto &a : st.cols[cc]) {
            std::vector<int> bits;
            for (int k = 0; k < 4; k++) {
                int n = 4 * k + cc;
                for (int t = 0; t < 4; t++) {
                    if ((col_nib(a.w, k) >> t) & 1) bits.push_back(4 * n + t);        // w1
                    if ((col_nib(a.r, k) >> t) & 1) bits.push_back(128 + 4 * n + t);  // rk1
                }
            }
            Syndrome T;
            SV.syn_bits(bits, T);
            Msk x;
            SV.reduce(T, x);
            col_syn[cc].push_back(T);
            col_x[cc].push_back(x);
            H1Mat cb{};
            for (int b : bits) for (int j = 0; j < TAU; j++) cb[j] ^= H1_OF_BIT[b][j];
            col_h1[cc].push_back(cb);
        }
    // Meet in the middle: residues of columns 0 + 1 in a hash table, looked up with
    // T0s + columns 2 + 3.
    auto hash_syn = [](const Syndrome &s) { u64 h = 0; for (int i = 0; i < SYN_WORDS; i++) h = h * 0x9E3779B97F4A7C15ULL ^ s.w[i]; return h; };
    std::unordered_map<u64, std::vector<std::pair<int, int>>> table01;
    for (size_t a = 0; a < st.cols[0].size(); a++)
        for (size_t b = 0; b < st.cols[1].size(); b++) {
            Syndrome s = col_syn[0][a];
            syn_xor(s, col_syn[1][b]);
            table01[hash_syn(s)].push_back({(int)a, (int)b});
        }
    st.cand.clear();
    for (size_t c = 0; c < st.cols[2].size(); c++)
        for (size_t d = 0; d < st.cols[3].size(); d++) {
            Syndrome s = T0s;
            syn_xor(s, col_syn[2][c]);
            syn_xor(s, col_syn[3][d]);
            auto it = table01.find(hash_syn(s));
            if (it == table01.end()) continue;
            for (auto &ab : it->second) {
                Syndrome z = s;
                syn_xor(z, col_syn[0][ab.first]);
                syn_xor(z, col_syn[1][ab.second]);
                if (syn_nonzero(z)) continue;  // hash collision
                AttackState::Cand K;
                K.c[0] = ab.first; K.c[1] = ab.second; K.c[2] = (int)c; K.c[3] = (int)d;
                Msk x = x0 ^ col_x[0][ab.first] ^ col_x[1][ab.second] ^ col_x[2][c] ^ col_x[3][d];
                for (int j = 0; j < TAU; j++)
                    K.h1[j] = h1_known[j] ^ col_h1[0][ab.first][j] ^ col_h1[1][ab.second][j] ^ col_h1[2][c][j] ^ col_h1[3][d][j];
                SV.effect(x, K.h1.data());
                st.cand.push_back(K);
            }
        }
    // h1 still undetermined after MAXCOLL collisions: keep every possible h1 (modulo INV).
    if (!vis.empty() && vis.size() <= 12) {
        std::vector<AttackState::Cand> all;
        for (auto &K : st.cand)
            for (int m = 0; m < (1 << vis.size()); m++) {
                AttackState::Cand K2 = K;
                for (size_t k = 0; k < vis.size(); k++)
                    if ((m >> k) & 1) for (int j = 0; j < TAU; j++) K2.h1[j] ^= vis[k][j];
                all.push_back(K2);
            }
        st.cand.swap(all);
    }
    // More than 12 directions of h1 left (the collision search stopped early): enumerating them
    // is not affordable, and keeping a single h1 would lose the right one without warning.
    // Section 6 fails explicitly (fail = s8, s8_free = number of directions).
    if (vis.size() > 12) st.cand.clear();
    res.s8_cand = (long)st.cand.size();
    for (auto &K : st.cand) {
        int t = Judge::h1_is_true(O, K.h1.data(), st.inv);
        for (int cc = 0; cc < 4; cc++) t &= Judge::col_is_true(O, cc, st.cols[cc][K.c[cc]].w, st.cols[cc][K.c[cc]].r);
        res.s8_ok |= t;
    }
    res.s8_q = O.nq - q0;
    res.t8 = now() - t0;
    return !st.cand.empty();
}

// ---------------------------------- Section 7 ----------------------------------
// For each nibble position j of rk2 and each candidate (w1, rk1, h1): pairs of states that
// differ only on nibble j right before rk2; the tweak difference u_delta is chosen so that
// h1(u_delta) cancels the difference expected after one round (up to U). A guess g of
// rk2[j] survives if the observable behaves as predicted (difference f(delta)) on all pairs.
static bool section7(Oracle &O, Rng &R, const Params &P, AttackState &st, Result &res) {
    double t0 = now();
    long q0 = O.nq;
    auto &c7 = st.cand7;
    c7.assign(st.cand.size(), AttackState::Cand7());
    for (size_t t = 0; t < st.cand.size(); t++) {
        c7[t].w1 = c7[t].rk1 = 0;
        for (int cc = 0; cc < 4; cc++) {
            c7[t].w1 |= uncol16(st.cols[cc][st.cand[t].c[cc]].w, cc);
            c7[t].rk1 |= uncol16(st.cols[cc][st.cand[t].c[cc]].r, cc);
        }
        c7[t].h1 = st.cand[t].h1;
        c7[t].us.build(c7[t].h1.data());
    }
    for (int j = 0; j < 16 && !c7.empty(); j++) {
        int c0 = (int)R.below(16), rc2 = nib(RC[1], j);
        std::vector<u64> z(P.ell4);  // states before rk2 (nibble j = c0)
        std::vector<u128> tw(P.ell4);
        for (int i = 0; i < P.ell4; i++) { z[i] = setnib(R.next(), j, c0); tw[i] = R.next128(); }
        int q = PINV[j], colq = q % 4;  // P sends nibble j to position q
        std::vector<AttackState::Cand7> kept;
        for (auto &K : c7) {
            // u_delta for each output difference delta of the S-box (one per delta, random)
            u128 ud[16];
            int okd[16] = {0};
            for (int d = 1; d < 16; d++) {
                u64 D = 0;
                for (int r = 0; r < 4; r++)
                    if (colq + 4 * r != q) D = setnib(D, colq + 4 * r, d);
                okd[d] = K.us.solve(D, ud[d], R);
            }
            u16 S = 0xFFFF;  // surviving guesses of rk2[j]
            for (int i = 0; i < P.ell4 && S; i++) {
                int y1 = st.obs(O.enc(plain_of(z[i], K.w1, K.rk1), tw[i]));
                for (int beta = 1; beta < 16 && S; beta++) {
                    u64 m2 = plain_of(setnib(z[i], j, c0 ^ beta), K.w1, K.rk1);
                    int y2[16], have[16] = {0};
                    for (int g = 0; g < 16; g++) {
                        if (!((S >> g) & 1)) continue;
                        int a = c0 ^ g ^ rc2, d = SB[a] ^ SB[a ^ beta];  // S-box output difference under guess g
                        if (!okd[d]) continue;
                        if (!have[d]) { y2[d] = st.obs(O.enc(m2, tw[i] ^ ud[d])); have[d] = 1; }
                        if ((y1 ^ y2[d]) != ffun(d)) S &= (u16)~(1u << g);
                    }
                }
            }
            K.rk2_set[j] = S;
            if (S) kept.push_back(K);
        }
        c7.swap(kept);
    }
    res.s9_surv = (int)c7.size();
    res.s9_q = O.nq - q0;
    if (c7.size() == 1) {
        int t = Judge::h1_is_true(O, c7[0].h1.data(), st.inv) && Judge::w1rk1_true(O, c7[0].w1, c7[0].rk1);
        u64 rk2t = Judge::rk2(O);
        for (int j = 0; j < 16; j++) t &= (c7[0].rk2_set[j] == (u16)(1u << nib(rk2t, j)));
        res.s9_ok = t;
    }
    res.t9 = now() - t0;
    return !c7.empty();
}

// ---------------------------- final exhaustive search ----------------------------
// For each surviving candidate: affine system of everything known, then enumeration of its
// solutions in Gray-code order (h1(t), h2(t) are linear in the key, so they are updated
// incrementally), checked against two known plaintext/ciphertext pairs.
static bool final_search(Oracle &O, Rng &R, const Params &P, AttackState &st, Result &res) {
    double t0 = now();
    u64 tm[2], tcph[2];
    u128 tt2[2];
    for (int i = 0; i < 2; i++) { tm[i] = R.next(); tt2[i] = R.next128(); tcph[i] = O.enc(tm[i], tt2[i]); }
    bool stop = false;  // the attack outputs the first key consistent with the two pairs
    // Blink64b: invisible directions of h1 in window coordinates y (reduced echelon form, pivot
    // coordinate ypiv[k] for vector YI[k]). Window coordinate y_t is entry (r, s) of h1 with
    // r = 63 - t + s.
    auto ycoord = [](const H1Mat &h, int t) { int s = t > 63 ? t - 63 : 0, r = 63 - t + s; return (int)((h[s] >> r) & 1); };
    std::vector<std::vector<char>> YI;
    std::vector<int> ypiv;
    for (auto &e : st.inv.v) {
        std::vector<char> y(NY);
        for (int t = 0; t < NY; t++) y[t] = (char)ycoord(e, t);
        for (size_t k = 0; k < YI.size(); k++)
            if (y[ypiv[k]]) for (int t = 0; t < NY; t++) y[t] ^= YI[k][t];
        int p = -1;
        for (int t = 0; t < NY && p < 0; t++) if (y[t]) p = t;
        if (p < 0) continue;
        for (size_t k = 0; k < YI.size(); k++)
            if (YI[k][p]) for (int t = 0; t < NY; t++) YI[k][t] ^= y[t];
        YI.push_back(y);
        ypiv.push_back(p);
    }
    std::vector<char> is_ypiv(NY, 0);
    for (int p : ypiv) is_ypiv[p] = 1;
    for (auto &K : st.cand7) {
        res.bf_n++;
        AffineSystem S;
        int ok = 1;
        for (int i = 0; i < 64; i++) { eq_bit(S, i, (K.w1 >> i) & 1, ok); eq_bit(S, 128 + i, (K.rk1 >> i) & 1, ok); }
        for (int j = 0; j < 16; j++)  // rk2 (Section 7)
            if (__builtin_popcount(K.rk2_set[j]) == 1) eq_nib(S, 3, j, __builtin_ctz(K.rk2_set[j]), ok);
        for (int n = 0; n < 16; n++) {
            eq_nib_K(S, 4, n, nib(RCP[2], n), ok);  // rk3 (WK)
            eq_nib_K(S, 5, n, nib(st.rk4g, n), ok);  // rk4 mod K (Section 4)
            if (st.A[n]) eq_nib_K(S, 6, n, nib(st.rk5g, n), ok); else eq_nib(S, 6, n, nib(st.rk5g, n), ok);
            if (st.B[n] == 0) eq_nib(S, 1, n, nib(st.w2g, n), ok);
            else if (st.B[n] == 1) eq_nib_K(S, 1, n, nib(st.w2g, n), ok);
        }
        // window coordinates, read off h1, which is only known up to span(INV): for t outside
        // the pivots, y_t + sum_k YI_k[t] y_{ypiv[k]} does not depend on the representative
        for (int t = 0; t < NY; t++) {
            if (is_ypiv[t]) continue;
            Equation eq{};
            int v = ycoord(K.h1, t);
            eq.a[ybit1(t) >> 6] ^= 1ULL << (ybit1(t) & 63);
            for (size_t k = 0; k < YI.size(); k++)
                if (YI[k][t]) {
                    int pb = ybit1(ypiv[k]);
                    eq.a[pb >> 6] ^= 1ULL << (pb & 63);
                    v ^= ycoord(K.h1, ypiv[k]);
                }
            eq.rhs = v;
            if (!S.add(eq)) ok = 0;
        }
        if (!ok) continue;
        int d = 448 - (int)S.rows.size();
        if (res.d < 0 || d < res.d) res.d = d;
        // parametrisation of the solutions: free variables = non-pivot columns
        std::vector<char> isp(448, 0);
        for (int pc : S.pivcol) isp[pc] = 1;
        std::vector<int> fr;
        for (int b = 0; b < 448; b++) if (!isp[b]) fr.push_back(b);
        u64 base[7] = {0, 0, 0, 0, 0, 0, 0};  // solution with all free variables at 0
        for (size_t k = 0; k < S.rows.size(); k++)
            if (S.rows[k].rhs) base[S.pivcol[k] >> 6] |= 1ULL << (S.pivcol[k] & 63);
        auto direction = [&](int f, u64 dv[7]) {  // change of the key when free variable f flips
            for (int w = 0; w < 7; w++) dv[w] = 0;
            dv[f >> 6] |= 1ULL << (f & 63);
            for (size_t k = 0; k < S.rows.size(); k++)
                if ((S.rows[k].a[f >> 6] >> (f & 63)) & 1) dv[S.pivcol[k] >> 6] ^= 1ULL << (S.pivcol[k] & 63);
        };
        int nhelp = d > P.bf_log ? d - P.bf_log : 0;
        res.bf_help += nhelp;
        u64 key0[7];
        for (int w = 0; w < 7; w++) key0[w] = base[w];
        for (int i = 0; i < nhelp; i++)  // HELP: the first nhelp free variables set to their true value
            if (Hint::key_bit(O, fr[i])) { u64 dv[7]; direction(fr[i], dv); for (int w = 0; w < 7; w++) key0[w] ^= dv[w]; }
        int n = d - nhelp;
        // per free variable: the 7 key words and h1(t0), h2(t0), h1(t1), h2(t1) of its direction
        std::vector<std::array<u64, 11>> D(n);
        auto hval = [&](const u64 kk[7], u128 t, int which) {
            u64 h = 0;
            for (int w = 0; w < 7; w++)
                for (u64 x = kk[w]; x; x &= x - 1) {
                    int b = 64 * w + __builtin_ctzll(x);
                    const u64 *H = which ? H2_OF_BIT[b] : H1_OF_BIT[b];
                    for (u128 y = t; y; y &= y - 1) h ^= H[ctz128(y)];
                }
            return h;
        };
        for (int i = 0; i < n; i++) {
            u64 dv[7];
            direction(fr[nhelp + i], dv);
            for (int w = 0; w < 7; w++) D[i][w] = dv[w];
            D[i][7] = hval(dv, tt2[0], 0); D[i][8] = hval(dv, tt2[0], 1);
            D[i][9] = hval(dv, tt2[1], 0); D[i][10] = hval(dv, tt2[1], 1);
        }
        u64 kk[7];
        for (int w = 0; w < 7; w++) kk[w] = key0[w];
        u64 a0 = hval(kk, tt2[0], 0), b0 = hval(kk, tt2[0], 1), a1 = hval(kk, tt2[1], 0), b1 = hval(kk, tt2[1], 1);
        u64 cnt = 0;
        for (u64 s = 0;; s++) {  // Gray code: step s flips free variable ctz(s)
            if (s) {
                int i = __builtin_ctzll(s);
                if (i >= n) break;
                for (int w = 0; w < 7; w++) kk[w] ^= D[i][w];
                a0 ^= D[i][7]; b0 ^= D[i][8]; a1 ^= D[i][9]; b1 ^= D[i][10];
            }
            cnt++;
            if (blink::enc(tm[0], kk, a0, b0) == tcph[0] && blink::enc(tm[1], kk, a1, b1) == tcph[1]) {
                stop = true;
                res.found = Judge::key_is_true(O, kk);  // statistics only
                break;
            }
            if (n == 0) break;
        }
        res.bf_tested += (long)cnt;
        if (stop) { res.d = d; break; }
    }
    res.bits_known = res.d >= 0 ? 448 - res.d : 0;
    res.tbf = now() - t0;
    return res.found != 0;
}

Result run_key(u64 seed, long idx, const Params &P) {
    Result res;
    res.idx = idx;
    double T0 = now();
    Rng R(seed);
    Key key = random_weak_key(R);
    Oracle O(key);
    AttackState st;
    const char *fail = nullptr;
    if (!section4(O, R, P, st, res)) fail = "s1";
    else if (!section5_1(O, R, P, st, res)) fail = "s2";
    else if (!section5_2(O, R, P, st, res)) fail = "s3";
    else if (!section6(O, R, P, st, res)) fail = "s8";
    else if (!section7(O, R, P, st, res)) fail = "s9";
    else if (!final_search(O, R, P, st, res)) fail = "bf";
    if (fail) res.fail = fail;
    res.total_q = O.nq;
    res.ttot = now() - T0;
    return res;
}

// =====================================================================================
// CSV output (one line per key; the columns are described at the top of main.cpp)
// =====================================================================================
// Formatting of one value.
template <class T> static std::string fmt(const char *f, T x) {
    char b[64];
    snprintf(b, sizeof b, f, x);
    return b;
}
std::vector<std::pair<std::string, std::string>> csv_fields(const Result &r) {
    std::vector<std::pair<std::string, std::string>> F;
    auto add = [&](const char *n, const std::string &val) { F.push_back({n, val}); };
    add("idx", fmt("%ld", r.idx));
    add("fail", r.fail.empty() ? "-" : r.fail);
    add("found", fmt("%d", r.found));
    add("s1_sol", fmt("%d", r.s1_sol));
    add("s1_ok", fmt("%d", r.s1_ok));
    add("s1_bits", fmt("%.0f", r.s1_bits));
    add("s1_listlog", fmt("%.3f", r.s1_listlog));
    add("s2_ok", fmt("%d", r.s2_ok));
    add("s2_q", fmt("%ld", r.s2_q));
    add("s2_fst", fmt("%ld", r.s2_fst));
    add("s2_snd", fmt("%ld", r.s2_snd));
    add("s3_ok", fmt("%d", r.s3_ok));
    add("s3_q", fmt("%ld", r.s3_q));
    add("s3_logc", fmt("%.2f", r.s3_logc));
    add("s3_n0", fmt("%d", r.s3_ncol[0]));
    add("s3_n1", fmt("%d", r.s3_ncol[1]));
    add("s3_n2", fmt("%d", r.s3_ncol[2]));
    add("s3_n3", fmt("%d", r.s3_ncol[3]));
    add("s8_ok", fmt("%d", r.s8_ok));
    add("s8_coll", fmt("%d", r.s8_coll));
    add("s8_rej", fmt("%d", r.s8_rej));
    add("s8_free", fmt("%d", r.s8_free));
    add("s8_inv", fmt("%d", r.s8_inv));
    add("s8_cand", fmt("%ld", r.s8_cand));
    add("s8_q", fmt("%ld", r.s8_q));
    add("s9_ok", fmt("%d", r.s9_ok));
    add("s9_surv", fmt("%d", r.s9_surv));
    add("s9_q", fmt("%ld", r.s9_q));
    add("d", fmt("%d", r.d));
    add("bits_known", fmt("%d", r.bits_known));
    add("bf_n", fmt("%d", r.bf_n));
    add("bf_help", fmt("%d", r.bf_help));
    add("bf_tested", fmt("%ld", r.bf_tested));
    add("total_q", fmt("%ld", r.total_q));
    add("t1", fmt("%.3f", r.t1));
    add("t2", fmt("%.3f", r.t2));
    add("t3", fmt("%.3f", r.t3));
    add("t8", fmt("%.3f", r.t8));
    add("t9", fmt("%.3f", r.t9));
    add("tbf", fmt("%.3f", r.tbf));
    add("ttot", fmt("%.3f", r.ttot));
    add("s8_tw", fmt("%ld", r.s8_tw));
    return F;
}
std::string csv_header() {
    std::string h;
    for (auto &f : csv_fields(Result())) h += (h.empty() ? "" : ",") + f.first;
    return h;
}
std::string csv_line(const Result &r) {
    std::string l;
    bool first = true;
    for (auto &f : csv_fields(r)) { l += (first ? "" : ",") + f.second; first = false; }
    return l;
}
}  // namespace blink64b
