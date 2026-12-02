// ss_blink.cpp -- Schroeppel-Shamir on Blink64a (Section 4 of the paper, recovery of w2, rk5 and
//                 the cosets of rk4), on the full lists: the measurement of Appendix B
//                 (Appendix B).
//
// =============================================================================================
// WHAT THE PROGRAM DOES
// =============================================================================================
//
//  1. It draws a weak key of Blink64a, restricted as in Appendix B (rk4 + rc4' in
//     (0x1 + <0x2, 0x5, 0xf>)^16), and encrypts 2048 messages: 128 tweak cubes, each made of
//     one fixed plaintext and 16 tweaks forming an affine subspace of dimension 4.
//
//  2. For each column j = 0..3 of the state, it enumerates the candidates for the 28 key bits
//     that act on this column in the last two rounds:
//        - column j of w2 ........................................ 16 bits
//        - column j of rk5 + rc5', modulo K on each nibble ........  8 bits (2 per nibble)
//        - the coset of rk4 on the 4 nibbles involved .............  4 bits (1 per nibble)
//     and computes for each candidate a SIGNATURE of 128 bits (one bit per cube).
//
//  3. The right key is the only choice of one candidate per column whose 4 signatures XOR to 0.
//     It is found with the algorithm of Schroeppel and Shamir.
//
//  4. It rebuilds w2, rk5 and the cosets of rk4 and compares them with the right key.
//
// =============================================================================================
// WHY A 4-XOR
// =============================================================================================
//
//  The distinguisher (Proposition 2) says that for a plaintext m and a tweak
//  cube T:
//
//        XOR_{t in T}  G( x(m,t) )  =  0
//
//  where x(m,t) is the state before the last two rounds and G the sum of g_0 over the 16
//  nibbles. The last two rounds split into 4 independent functions of 16 bits (Lemma
//  Lemma 5): 4 of the 16 nibbles of x (the set D_j) only depend on column j of the
//  ciphertext and on the 28 key bits above. Hence G = G_0 + G_1 + G_2 + G_3, and the equation
//  becomes
//
//        eps_0 + eps_1 + eps_2 + eps_3 = 0,     with  eps_j = XOR_{t in T} G_j(...)
//
//  where eps_j only depends on the candidate of column j. Each cube gives one equation; with
//  128 cubes, the signature of a candidate is the vector of its 128 bits eps_j. A wrong choice
//  of 4 candidates passes the 128 equations with probability 2^-128.
//
// =============================================================================================
// SCHROEPPEL-SHAMIR, XOR VERSION
// =============================================================================================
//
//  Four lists L_0..L_3 of N = 2^R signatures. We look for x0 + x1 = x2 + x3 (+ = XOR).
//
//  For the solution, the R low bits of x0 + x1 are equal to some unknown value sigma. We try
//  all the values of sigma (2^R) and, for each of them:
//
//    phase 1: store in a hash table all the pairs (x0, x1) such that low(x0 + x1) = sigma.
//             There are about N of them (N^2 pairs, one in 2^R qualifies).
//    phase 2: for each pair (x2, x3) such that low(x2 + x3) = sigma, look x2 + x3 up in the
//             table.
//
//  Cost: 2^R values of sigma, about 2N operations each -> time 2N^2 = 2^(2R+1) hash-table
//  operations, memory about N. For R = 28 (the restricted variant of Appendix B): 2^57.
//
//  To find quickly the x1 such that low(x0 + x1) = sigma, i.e. low(x1) = low(x0) + sigma, each
//  list is sorted by its R low bits ("buckets").
//
// =============================================================================================
// REDUCED SCALE
// =============================================================================================
//
//  With R < 28, only R bits per column are unknown; the 28 - R others are set to their right
//  value. The unknown bits are taken in the order: coset of rk4 (4), rk5 (8), then w2 (16).
//  The algorithm is exactly the same, on lists of 2^R elements instead of 2^28. The right
//  value is only used to set these known bits and to check the result.
//
// =============================================================================================
// USAGE
// =============================================================================================
//
//  ./ss_blink [--R 20] [--mode shared] [--seed 1] [--start 0] [--count all] [--truth 1]
//             [--report 60] [--threads T]
//     --R        unknown bits per column (1..28; 28 = the variant of Appendix B)
//     --mode     shared = one table, all the threads work together on each sigma
//                         (smallest memory; the only possible mode for R = 28)
//                local  = each thread processes its own values of sigma with its own table
//                         (faster for R <= 24, but a table of 48 x 2^R bytes per thread)
//     --seed     seed of the weak key and of the data
//     --start, --count   range of sigma processed (to measure on a few values of sigma, or to
//                split the computation)
//     --truth    1 = process first the sigma of the right solution (immediate check)
//     --report   seconds between two progress lines
//     --threads  number of threads (default: all, or OMP_NUM_THREADS)

#include "../64a/blink.hpp"
#include <cstdlib>
#include <cstring>
#include <cstdio>
#include <cmath>
#include <vector>
#include <string>
#include <omp.h>
#include <sys/mman.h>
using namespace std;

namespace blink = blink64a::blink;
using blink64a::u64;


// =============================================================================================
// 1. Nibbles and columns
// =============================================================================================

// A 64-bit state is stored on 8 bytes; nibble n (0..15) is in byte n/2 (low nibble for even n),
// i.e. bits 4n..4n+3 of the little-endian 64-bit word. Nibble n is in row n/4 and column n%4.
static uint8_t get_nibble(const uint8_t *s, int n) { return (n & 1) ? (s[n/2] >> 4) : (s[n/2] & 0xf); }
static void    set_nibble(uint8_t *s, int n, uint8_t v) {
    if (n & 1) s[n/2] = (s[n/2] & 0x0f) | (v << 4);
    else       s[n/2] = (s[n/2] & 0xf0) | v;
}
static u64  load64(const uint8_t *s)       { u64 x; memcpy(&x, s, 8); return x; }
static void store64(uint8_t *s, u64 x)     { memcpy(s, &x, 8); }

// Column j of a state, packed on 16 bits: the nibble of row r goes to bits 4r..4r+3.
static uint16_t get_column(const uint8_t s[8], int j) {
    uint16_t v = 0;
    for (int r = 0; r < 4; r++) v |= (uint16_t)get_nibble(s, j + 4*r) << (4*r);
    return v;
}
static void set_column(uint8_t s[8], int j, uint16_t v) {
    for (int r = 0; r < 4; r++) set_nibble(s, j + 4*r, (v >> (4*r)) & 0xf);
}

// K = <0x7, 0x8>: the key additions that leave the invariant g_0 unchanged.
static const uint8_t K0[4] = {0x0, 0x7, 0x8, 0xf};
static int index_in_K0(uint8_t x) { for (int i = 0; i < 4; i++) if (K0[i] == x) return i; return -1; }

// 0x1 + <0x2, 0x5, 0xf>: the values allowed for a nibble of rk4 + rc4' in Appendix B.
static const uint8_t ONE_PLUS_V[8] = {0x1, 0x3, 0x4, 0x6, 0x9, 0xb, 0xc, 0xe};

// Round constants as bytes: RC_B[i] = rc_{i+1}, RCP_B[i] = rc'_{i+1}.
static uint8_t RC_B[5][8], RCP_B[5][8];


// =============================================================================================
// 2. Precomputed tables for the last two rounds, restricted to one column
// =============================================================================================

// S16[w]    : S-box applied to the 4 nibbles of a 16-bit column w.
static uint16_t S16[1 << 16];

// Dpos[j][r] : the nibble of the state x (before the last two rounds) that comes from row r of
//              column j after the permutation. The 4 nibbles Dpos[j][0..3] form D_j.
static int Dpos[4][4];

// g0_after_S[x][c] = g_0( rep_c + S(x) ), where rep_0 = 0x1 and rep_1 = 0x4 represent the two
// possible cosets of M(rk4 + rc4') on a nibble. g_0(y) = bit0(S(y)) + bit2(S(y)).
static uint8_t g0_after_S[16][2];

// G_ALL_COSETS[r][x] : 16-bit word whose bit k is g0_after_S[x][ bit r of k ].
// This handles at once the 16 possible choices of the coset of rk4 on a column (4 nibbles,
// 1 bit each -> 16 patterns k): one XOR of words instead of 16 separate computations.
static uint16_t G_ALL_COSETS[4][16];

static void init_tables() {
    blink::init();
    for (int i = 0; i < 5; i++) { store64(RC_B[i], blink::RC[i]); store64(RCP_B[i], blink::RCP[i]); }
    for (int w = 0; w < 65536; w++) {
        uint16_t o = 0;
        for (int r = 0; r < 4; r++) o |= (uint16_t)blink::SB[(w >> (4*r)) & 0xf] << (4*r);
        S16[w] = o;
    }
    for (int n = 0; n < 16; n++) { int p = blink::PBOX[n]; Dpos[p & 3][p >> 2] = n; }

    uint8_t g0[16];
    for (int y = 0; y < 16; y++) g0[y] = ((blink::SB[y] >> 0) ^ (blink::SB[y] >> 2)) & 1;
    for (int x = 0; x < 16; x++) {
        g0_after_S[x][0] = g0[0x1 ^ blink::SB[x]];
        g0_after_S[x][1] = g0[0x4 ^ blink::SB[x]];
    }
    for (int r = 0; r < 4; r++)
        for (int x = 0; x < 16; x++) {
            uint16_t w = 0;
            for (int k = 0; k < 16; k++) if (g0_after_S[x][(k >> r) & 1]) w |= (uint16_t)1 << k;
            G_ALL_COSETS[r][x] = w;
        }
}

// MixColumns restricted to one column: each output nibble = XOR of the three other ones,
// i.e. (XOR of the four) + itself.
static inline uint16_t mix_column(uint16_t w) {
    uint16_t t = w ^ (w >> 8); t ^= t >> 4;           // t & 0xf = XOR of the 4 nibbles
    return w ^ (uint16_t)((t & 0xf) * 0x1111);
}


// =============================================================================================
// 3. Weak key and encryption
// =============================================================================================

// Sets each nibble of dst to rc + (an element drawn at random in cls).
static void random_in_coset(uint8_t *dst, const uint8_t *rc, const uint8_t *cls, int ncls) {
    for (int n = 0; n < 16; n++) set_nibble(dst, n, get_nibble(rc, n) ^ cls[rand() % ncls]);
}

// Master key: bytes 0-7 = w1, 8-15 = w2, 16-23 = rk1, ..., 48-55 = rk5.
static const int KEY_BYTES = 56;
static void random_weak_key(uint8_t mk[KEY_BYTES]) {
    for (int i = 0; i < KEY_BYTES; i++) mk[i] = rand() & 0xff;
    random_in_coset(mk + 16, RCP_B[0], K0, 4);           // rk1 in rc1' + K^16
    random_in_coset(mk + 32, RCP_B[2], K0, 4);           // rk3 in rc3' + K^16
    random_in_coset(mk + 40, RCP_B[3], ONE_PLUS_V, 8);   // rk4 in rc4' + (0x1 + <0x2,0x5,0xf>)^16
    random_in_coset(mk + 48, RC_B[4], K0, 4);            // rk5 in rc5  + K^16
}

// Encryption with the implementation of src/64a/blink.hpp.
struct Cipher {
    u64 k[7];
    blink64a::HTab H1, H2;
    explicit Cipher(const uint8_t mk[KEY_BYTES]) {
        for (int i = 0; i < 7; i++) k[i] = load64(mk + 8*i);
        u64 c1[64], c2[64];
        blink::hcols(k, c1, c2);
        H1.build(c1); H2.build(c2);
    }
    void encrypt(const uint8_t tweak[8], const uint8_t pt[8], uint8_t ct[8]) const {
        u64 t = load64(tweak);
        store64(ct, blink::enc(load64(pt), k, H1(t), H2(t)));
    }
};


// =============================================================================================
// 4. Data: 128 cubes of 16 tweaks
// =============================================================================================

static const int NCUBES = 128;                  // = number of bits of a signature

// ct_col[j][16*cube + i] : column j of ciphertext number i of the cube.
static uint16_t ct_col[4][NCUBES * 16];

// Cube = one plaintext m and the 16 tweaks t0 + (combinations of v0, v1, v2, v3).
static void collect_data(const uint8_t mk[KEY_BYTES]) {
    const Cipher E(mk);
    for (int cube = 0; cube < NCUBES; cube++) {
        uint8_t pt[8], t0[8], v[4][8];
        for (int i = 0; i < 8; i++) { pt[i] = rand() & 0xff; t0[i] = rand() & 0xff; }
        for (int b = 0; b < 4; b++) for (int i = 0; i < 8; i++) v[b][i] = rand() & 0xff;
        for (int i = 0; i < 16; i++) {
            uint8_t tweak[8], ct[8];
            memcpy(tweak, t0, 8);
            for (int b = 0; b < 4; b++) if ((i >> b) & 1) for (int k = 0; k < 8; k++) tweak[k] ^= v[b][k];
            E.encrypt(tweak, pt, ct);
            for (int j = 0; j < 4; j++) ct_col[j][16*cube + i] = get_column(ct, j);
        }
    }
}


// =============================================================================================
// 5. 128-bit signatures
// =============================================================================================

struct Sig {
    uint64_t lo = 0, hi = 0;                    // bits 0..63 and 64..127
    void set(int bit) { if (bit < 64) lo |= 1ull << bit; else hi |= 1ull << (bit - 64); }
};
static inline Sig  operator^(Sig a, Sig b) { Sig s; s.lo = a.lo ^ b.lo; s.hi = a.hi ^ b.hi; return s; }
static inline bool is_zero(Sig a)          { return (a.lo | a.hi) == 0; }


// =============================================================================================
// 6. Candidates of a column and reduced scale
// =============================================================================================

// A candidate for the 28 key bits of a column.
struct Candidate {
    uint16_t w2;        // column of w2 (16 bits)
    int      rk5;       // column of rk5 + rc5': for each row r, 2 bits = index in K0
    int      rk4;       // coset of M(rk4 + rc4'): bit r = 0 -> coset of 0x1, 1 -> coset of 0x4
};

// Column of rk5 + rc5' given by the index rk5 of a candidate.
// Base of the coset: column j of rc5 + rc5' (since rk5 is in rc5 + K^16).
static uint16_t rk5_column(int j, int rk5_index) {
    uint8_t rc[8];
    for (int i = 0; i < 8; i++) rc[i] = RC_B[4][i] ^ RCP_B[4][i];
    uint16_t v = get_column(rc, j);
    for (int r = 0; r < 4; r++) v ^= (uint16_t)K0[(rk5_index >> (2*r)) & 3] << (4*r);
    return v;
}

// Signature of a candidate, direct computation (slow, used as a reference).
// For each ciphertext c of the cube: invert the last two rounds on column j,
//   b = M( S(c + w2) ) + rk5,   then for each row r: g_0( rk4_r + S(b_r) ),
// and XOR everything over the 16 ciphertexts of the cube.
static Sig signature_direct(int j, const Candidate &cand) {
    uint16_t rk5 = rk5_column(j, cand.rk5);
    Sig s;
    for (int cube = 0; cube < NCUBES; cube++) {
        int e = 0;
        for (int i = 0; i < 16; i++) {
            uint16_t b = mix_column(S16[ct_col[j][16*cube + i] ^ cand.w2]) ^ rk5;
            for (int r = 0; r < 4; r++) e ^= g0_after_S[(b >> (4*r)) & 0xf][(cand.rk4 >> r) & 1];
        }
        if (e) s.set(cube);
    }
    return s;
}

// Scale: which bits of the candidate are unknown (enumerated); the others are the right ones.
// A candidate of the list is designated by its index:
//     index = (bits of w2) << (n_rk5 + n_rk4)  |  (bits of rk5) << n_rk4  |  (bits of rk4)
// where "bits of X" = the n_X low bits of X.
struct Scale {
    int R, n_rk4, n_rk5, n_w2;
    uint32_t mask_rk4, mask_rk5, mask_w2;

    explicit Scale(int R_) : R(R_) {
        n_rk4 = R < 4 ? R : 4;
        n_rk5 = (R - n_rk4) < 8 ? (R - n_rk4) : 8;
        n_w2  = R - n_rk4 - n_rk5;
        mask_rk4 = (1u << n_rk4) - 1; mask_rk5 = (1u << n_rk5) - 1; mask_w2 = (1u << n_w2) - 1;
    }
    Candidate from_index(uint32_t index, const Candidate &truth) const {
        Candidate c;
        c.rk4 = (truth.rk4 & ~mask_rk4) | (index & mask_rk4);
        c.rk5 = (truth.rk5 & ~mask_rk5) | ((index >> n_rk4) & mask_rk5);
        c.w2  = (uint16_t)((truth.w2 & ~mask_w2) | ((index >> (n_rk4 + n_rk5)) & mask_w2));
        return c;
    }
    uint32_t index_of(const Candidate &c) const {
        return ((uint32_t)(c.w2 & mask_w2) << (n_rk4 + n_rk5)) | ((uint32_t)(c.rk5 & mask_rk5) << n_rk4)
             | (uint32_t)(c.rk4 & mask_rk4);
    }
};

// Builds the list of column j: out[index] = signature of the candidate.
//
// Fast method: for fixed (w2, rk5), compute for each cube a 16-bit word W whose bit k is the
// signature bit of the candidate with coset rk4 = k (the 16 cosets at once, thanks to
// G_ALL_COSETS). The signature of the candidate (w2, rk5, k) is then made of the bits k of the
// 128 words W.
static void build_list(int j, const Scale &sc, const Candidate &truth, Sig *out) {
    const long n_pairs = 1L << (sc.n_w2 + sc.n_rk5);             // number of (w2, rk5) enumerated
#pragma omp parallel
    {
        vector<uint16_t> after_mix(NCUBES * 16);                  // M(S(c + w2)) for each ciphertext
        uint16_t W[NCUBES];
#pragma omp for schedule(dynamic, 16)
        for (long p = 0; p < n_pairs; p++) {
            Candidate c = sc.from_index((uint32_t)(p << sc.n_rk4), truth);   // rk4 set below
            uint16_t rk5 = rk5_column(j, c.rk5);

            for (int i = 0; i < NCUBES * 16; i++) after_mix[i] = mix_column(S16[ct_col[j][i] ^ c.w2]);

            for (int cube = 0; cube < NCUBES; cube++) {
                uint16_t w = 0;
                for (int i = 0; i < 16; i++) {
                    uint16_t b = after_mix[16*cube + i] ^ rk5;
                    w ^= G_ALL_COSETS[0][b & 0xf] ^ G_ALL_COSETS[1][(b >> 4) & 0xf]
                       ^ G_ALL_COSETS[2][(b >> 8) & 0xf] ^ G_ALL_COSETS[3][b >> 12];
                }
                W[cube] = w;
            }

            for (uint32_t u = 0; u <= sc.mask_rk4; u++) {             // enumerated cosets of rk4
                int k = (truth.rk4 & ~sc.mask_rk4) | u;
                Sig s;
                for (int cube = 0; cube < NCUBES; cube++) if ((W[cube] >> k) & 1) s.set(cube);
                out[((uint64_t)p << sc.n_rk4) | u] = s;
            }
        }
    }
}


// =============================================================================================
// 7. Lists sorted by buckets
// =============================================================================================

// List sorted by the R low bits of the signature.
// The elements of bucket b (low(sig) = b) are at positions first[b] .. first[b+1] - 1.
// index[pos] = index of the original candidate (to rebuild the key at the end).
struct SortedList {
    vector<Sig>      sig;
    vector<uint32_t> index;
    vector<uint32_t> first;
};

static void sort_by_low_bits(const vector<Sig> &raw, SortedList &out) {
    const size_t N = raw.size();
    const uint64_t low = N - 1;                                   // mask of the R low bits
    out.sig.resize(N); out.index.resize(N); out.first.assign(N + 1, 0);
    for (size_t i = 0; i < N; i++) out.first[(raw[i].lo & low) + 1]++;          // bucket sizes
    for (size_t b = 0; b < N; b++) out.first[b + 1] += out.first[b];            // bucket starts
    vector<uint32_t> next(out.first.begin(), out.first.end() - 1);
    for (size_t i = 0; i < N; i++) {
        uint32_t pos = next[raw[i].lo & low]++;
        out.sig[pos] = raw[i]; out.index[pos] = (uint32_t)i;
    }
}


// =============================================================================================
// 8. Hash table of the pairs (x0, x1)
// =============================================================================================
//
// Open addressing (if the slot is taken, try the next one), 2N slots of 24 bytes.
//
// To avoid clearing the table (several GiB) for each sigma, each slot carries a tag that
// contains the sigma that filled it. A slot whose tag belongs to an older sigma is empty.
//
// 64-bit tag:  [1 = slot filled] [sigma: R bits] [bits R..62 of sum.lo: 63-R bits]
// The R low bits of sum.lo are equal to sigma by construction; with the tag and sum.hi, 127 of
// the 128 bits are compared. The caller does the full check.
//
// The table is allocated in huge pages (2 MiB, madvise): with 4 KiB pages, each random access to
// a table of several GiB would also cost a TLB miss.

class PairTable {
public:
    explicit PairTable(int R) : R_(R), size_(2ull << R), key_bits_(63 - R) {
        const size_t HUGE = 2u << 20;
        map_bytes_ = size_ * sizeof(Slot) + HUGE;                 // room to align on 2 MiB
        void *p = mmap(nullptr, map_bytes_, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (p == MAP_FAILED) { fprintf(stderr, "cannot allocate the hash table\n"); exit(1); }
        map_ = p;
        slots_ = (Slot *)(((uintptr_t)p + HUGE - 1) & ~(uintptr_t)(HUGE - 1));
#ifdef MADV_HUGEPAGE                                              // Linux; elsewhere: normal pages
        madvise(slots_, size_ * sizeof(Slot), MADV_HUGEPAGE);     // memory already zero (mmap)
#endif
    }
    ~PairTable() { munmap(map_, map_bytes_); }

    // Prefetches the home slot of sum (to overlap the memory latencies).
    void prefetch(Sig sum) const { __builtin_prefetch(&slots_[home(sum)], 1); }

    // New sigma: the table is "cleared" at once.
    void new_sigma(uint64_t sigma) { current_ = (1ull << R_) | sigma; }

    // Inserts a pair. May be called by several threads at the same time: the slot is reserved
    // by a compare-and-swap on the tag.
    void insert(Sig sum, uint32_t pos0, uint32_t pos1) {
        const uint64_t tag = make_tag(sum);
        for (uint64_t h = home(sum);; h = next(h)) {
            uint64_t old = __atomic_load_n(&slots_[h].tag, __ATOMIC_RELAXED);
            while (!is_current(old)) {                    // free slot (empty or older sigma)
                if (__atomic_compare_exchange_n(&slots_[h].tag, &old, tag, false,
                                                __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
                    slots_[h].hi = sum.hi; slots_[h].pos0 = pos0; slots_[h].pos1 = pos1;
                    return;
                }
                // another thread took the slot meanwhile: old was updated, test again
            }
        }
    }

    // Calls found(pos0, pos1) for each stored pair whose sum looks like sum.
    // Only call once all the insertions of the sigma are done.
    template <class F> void lookup(Sig sum, F found) const {
        const uint64_t tag = make_tag(sum);
        for (uint64_t h = home(sum); is_current(slots_[h].tag); h = next(h))
            if (slots_[h].tag == tag && slots_[h].hi == sum.hi) found(slots_[h].pos0, slots_[h].pos1);
    }

    size_t bytes() const { return size_ * sizeof(Slot); }

private:
    struct Slot { uint64_t tag; uint64_t hi; uint32_t pos0, pos1; };

    uint64_t make_tag(Sig s) const {
        return (current_ << key_bits_) | ((s.lo >> R_) & ((1ull << key_bits_) - 1));
    }
    bool is_current(uint64_t tag) const { return (tag >> key_bits_) == current_; }
    uint64_t home(Sig s) const { return ((s.lo >> R_) * 0x9E3779B97F4A7C15ull) >> (64 - (R_ + 1)); }
    uint64_t next(uint64_t h) const { return (h + 1) & (size_ - 1); }

    int      R_;
    uint64_t size_;
    int      key_bits_;
    uint64_t current_ = 0;
    Slot    *slots_;
    void    *map_;
    size_t   map_bytes_;
};


// Memory of the process in huge pages (AnonHugePages of /proc/self/smaps_rollup), in bytes.
// Checks that the tables did get huge pages (otherwise: fragmented memory).
static double huge_page_bytes() {
    FILE *f = fopen("/proc/self/smaps_rollup", "r");
    if (!f) return -1;
    char line[256]; double kb = -1;
    while (fgets(line, sizeof line, f)) if (sscanf(line, "AnonHugePages: %lf kB", &kb) == 1) break;
    fclose(f);
    return kb * 1024;
}
static void print_huge_pages(double table_bytes) {
    double h = huge_page_bytes();
    if (h < 0) printf("  huge pages: not reported by this system\n");   // no /proc (not Linux)
    else printf("  huge pages: %.0f MiB out of %.0f MiB of tables\n", h / (1u << 20), table_bytes / (1u << 20));
    fflush(stdout);
}


// =============================================================================================
// 9. Schroeppel-Shamir: processing one sigma
// =============================================================================================

struct Solution { uint32_t index[4]; };           // index of the candidate kept in each column

// The operations on the table are done in batches of BATCH: the BATCH pairs are computed and
// their slots prefetched, then they are processed. The BATCH memory accesses overlap instead of
// waiting for each other.
static const int BATCH = 32;
struct PendingPair { Sig sum; uint32_t a, b; };    // (sum, position in L_0|L_2, in L_1|L_3)

// parallel = true : the threads share this sigma (mode shared);
// parallel = false: the calling thread processes this sigma alone (mode local).
static void search_sigma(uint64_t sigma, const SortedList L[4], PairTable &table,
                         vector<Solution> &solutions, bool parallel) {
    const size_t N = L[0].sig.size();
    const uint64_t low = N - 1;
    table.new_sigma(sigma);

    // Phase 1: all the pairs (x0, x1) with low(x0 + x1) = sigma, stored in the table.
    // The x1 that qualify for x0 are exactly those of bucket low(x0) + sigma of L_1.
#pragma omp parallel if (parallel)
    {
        PendingPair batch[BATCH];
        int n = 0;
        auto flush = [&]() {
            for (int i = 0; i < n; i++) table.insert(batch[i].sum, batch[i].a, batch[i].b);
            n = 0;
        };
#pragma omp for schedule(static)
        for (size_t p0 = 0; p0 < N; p0++) {
            const Sig x0 = L[0].sig[p0];
            const uint64_t b = (x0.lo ^ sigma) & low;
            for (uint32_t p1 = L[1].first[b]; p1 < L[1].first[b + 1]; p1++) {
                batch[n] = {x0 ^ L[1].sig[p1], (uint32_t)p0, p1};
                table.prefetch(batch[n].sum);
                if (++n == BATCH) flush();
            }
        }
        flush();
    }

    // Phase 2: all the pairs (x2, x3) with low(x2 + x3) = sigma, looked up in the table.
#pragma omp parallel if (parallel)
    {
        PendingPair batch[BATCH];
        int n = 0;
        auto flush = [&]() {
            for (int i = 0; i < n; i++) {
                const Sig sum23 = batch[i].sum;
                const uint32_t p2 = batch[i].a, p3 = batch[i].b;
                table.lookup(sum23, [&](uint32_t p0, uint32_t p1) {
                    if (!is_zero(L[0].sig[p0] ^ L[1].sig[p1] ^ sum23)) return;    // full check
                    Solution s = {{L[0].index[p0], L[1].index[p1], L[2].index[p2], L[3].index[p3]}};
#pragma omp critical
                    {
                        solutions.push_back(s);
                        printf("  >> solution found (sigma = %llu)\n", (unsigned long long)sigma);
                        fflush(stdout);
                    }
                });
            }
            n = 0;
        };
#pragma omp for schedule(static)
        for (size_t p2 = 0; p2 < N; p2++) {
            const Sig x2 = L[2].sig[p2];
            const uint64_t b = (x2.lo ^ sigma) & low;
            for (uint32_t p3 = L[3].first[b]; p3 < L[3].first[b + 1]; p3++) {
                batch[n] = {x2 ^ L[3].sig[p3], (uint32_t)p2, p3};
                table.prefetch(batch[n].sum);
                if (++n == BATCH) flush();
            }
        }
        flush();
    }
}


// =============================================================================================
// 10. Main program
// =============================================================================================

struct Options {
    int       R       = 20;
    unsigned  seed    = 1;
    uint64_t  start   = 0;
    long long count   = -1;         // -1 = all the values of sigma from start
    int       truth   = 1;
    double    report  = 60;
    bool      local   = false;      // mode: false = shared, true = local
    int       threads = 0;          // 0 = default of OpenMP
};

static const char *USAGE =
    "Usage: ./ss_blink [--R 20] [--mode shared|local] [--seed 1] [--start 0] [--count N|all]\n"
    "                  [--truth 1] [--report 60] [--threads T]\n"
    "Schroeppel-Shamir of Section 4 on Blink64a, with R unknown key bits per column (lists of\n"
    "2^R elements; R = 28 is the restricted variant of Appendix B). See the head of\n"
    "src/ss/ss_blink.cpp and README.md.\n";

static Options parse_options(int argc, char **argv) {
    Options o;
    for (int i = 1; i < argc; i++) {
        string k = argv[i];
        if (k == "--help" || k == "-h") { fputs(USAGE, stdout); exit(0); }
        if (i + 1 >= argc) { fprintf(stderr, "missing value after %s\n%s", k.c_str(), USAGE); exit(1); }
        string v = argv[++i];
        if      (k == "--R")       o.R = atoi(v.c_str());
        else if (k == "--seed")    o.seed = (unsigned)atoi(v.c_str());
        else if (k == "--start")   o.start = strtoull(v.c_str(), 0, 0);
        else if (k == "--count")   o.count = (v == "all") ? -1 : atoll(v.c_str());
        else if (k == "--truth")   o.truth = atoi(v.c_str());
        else if (k == "--report")  o.report = atof(v.c_str());
        else if (k == "--threads") o.threads = atoi(v.c_str());
        else if (k == "--mode" && (v == "shared" || v == "local")) o.local = (v == "local");
        else { fprintf(stderr, "unknown option: %s\n%s", k.c_str(), USAGE); exit(1); }
    }
    if (o.R < 1 || o.R > 28) { fprintf(stderr, "R must be between 1 and 28\n"); exit(1); }
    const uint64_t n_sigma = 1ull << o.R;
    if (o.start >= n_sigma) { fprintf(stderr, "start must be < 2^R\n"); exit(1); }
    if (o.count < 0 || o.start + (uint64_t)o.count > n_sigma) o.count = (long long)(n_sigma - o.start);
    return o;
}

int main(int argc, char **argv) {
    const Options opt = parse_options(argc, argv);
    if (opt.threads > 0) omp_set_num_threads(opt.threads);
    const Scale   sc(opt.R);
    const size_t  N = (size_t)1 << opt.R;
    const double  t_start = omp_get_wtime();

    srand(opt.seed);
    init_tables();

    // --- Weak key and data -------------------------------------------------------------------
    uint8_t mk[KEY_BYTES];
    random_weak_key(mk);
    collect_data(mk);

    // --- The right value, in the parametrisation of the candidates (used to set the known bits
    //     and to check the result; the search itself does not use it) -------------------------
    uint8_t w2[8], rk5_plus_rc[8], mix_rk4[8];
    for (int i = 0; i < 8; i++) {
        w2[i]          = mk[8 + i];
        rk5_plus_rc[i] = mk[48 + i] ^ RCP_B[4][i];
        mix_rk4[i]     = mk[40 + i] ^ RCP_B[3][i];
    }
    store64(mix_rk4, blink::M(load64(mix_rk4)));                  // M(rk4 + rc4')

    Candidate truth[4];
    Sig truth_sig[4];
    for (int j = 0; j < 4; j++) {
        truth[j].w2 = get_column(w2, j);
        uint16_t delta = rk5_column(j, 0) ^ get_column(rk5_plus_rc, j);   // offset from the coset base
        truth[j].rk5 = 0;
        for (int r = 0; r < 4; r++) {
            int q = index_in_K0((delta >> (4*r)) & 0xf);
            if (q < 0) { fprintf(stderr, "key outside WK (rk5)\n"); return 1; }
            truth[j].rk5 |= q << (2*r);
        }
        truth[j].rk4 = 0;
        for (int r = 0; r < 4; r++)
            if (index_in_K0(get_nibble(mix_rk4, Dpos[j][r]) ^ 0x1) < 0) truth[j].rk4 |= 1 << r;
        truth_sig[j] = signature_direct(j, truth[j]);
    }
    const Sig truth_xor = truth_sig[0] ^ truth_sig[1] ^ truth_sig[2] ^ truth_sig[3];

    printf("Schroeppel-Shamir on Blink64a (weak key, seed %u)\n", opt.seed);
    printf("  data: %d cubes of 16 tweaks = %d encryptions, signatures of %d bits\n",
           NCUBES, NCUBES * 16, NCUBES);
    printf("  R = %d unknown bits per column (rk4 %d, rk5 %d, w2 %d): 4 lists of 2^%d, space 2^%d\n",
           opt.R, sc.n_rk4, sc.n_rk5, sc.n_w2, opt.R, 4 * opt.R);
    const int n_tables = opt.local ? omp_get_max_threads() : 1;
    printf("  threads: %d   mode: %s   estimated memory: %.2f GiB\n", omp_get_max_threads(),
           opt.local ? "local (one table per thread)" : "shared (one common table)",
           (double)N * (16 + 4 * (16 + 4 + 4) + n_tables * 2 * 24) / (1u << 30));
    printf("  check: XOR of the 4 right signatures = %016llx%016llx -> %s\n",
           (unsigned long long)truth_xor.hi, (unsigned long long)truth_xor.lo,
           is_zero(truth_xor) ? "0, OK" : "NOT ZERO, STOP");
    fflush(stdout);
    if (!is_zero(truth_xor)) return 1;

    // --- Building and sorting the 4 lists ----------------------------------------------------
    double t = omp_get_wtime();
    SortedList L[4];
    {
        vector<Sig> raw(N);
        for (int j = 0; j < 4; j++) {
            build_list(j, sc, truth[j], raw.data());
            Sig s = raw[sc.index_of(truth[j])];                   // check: fast method = direct one
            if (!is_zero(s ^ truth_sig[j])) {
                printf("  ERROR: list %d, the right signature is not at its place\n", j);
                return 1;
            }
            sort_by_low_bits(raw, L[j]);
        }
    }
    const double t_lists = omp_get_wtime() - t;
    printf("  lists built and sorted in %.1f s\n", t_lists);

    // --- Schroeppel-Shamir -------------------------------------------------------------------
    vector<Solution> solutions;

    // Order of the values of sigma: the right one first (if truth = 1), then the given range.
    const uint64_t sigma_truth = (truth_sig[0] ^ truth_sig[1]).lo & (N - 1);
    vector<uint64_t> todo;
    if (opt.truth) todo.push_back(sigma_truth);
    for (uint64_t s = opt.start; s < opt.start + (uint64_t)opt.count; s++)
        if (!(opt.truth && s == sigma_truth)) todo.push_back(s);

    printf("  sigma processed: [%llu, %llu) out of 2^%d%s\n", (unsigned long long)opt.start,
           (unsigned long long)(opt.start + opt.count), opt.R,
           opt.truth ? ", starting with the right one" : "");
    fflush(stdout);

    // Progress (called after each sigma).
    const double t_search = omp_get_wtime();
    double t_last_report = t_search;
    size_t done = 0;
    auto sigma_done = [&]() {
        bool print = false; size_t d = 0; double now = 0;
#pragma omp critical(progress)
        {
            d = ++done; now = omp_get_wtime();
            if (now - t_last_report >= opt.report || d == todo.size()) { print = true; t_last_report = now; }
        }
        if (!print) return;
        double per_sigma = (now - t_search) / d;
        double all_sigma = per_sigma * (double)(1ull << opt.R);
#pragma omp critical(output)
        {
            printf("  [%zu/%zu sigma]  %.4g s/sigma  left %.3g s  | all 2^%d sigma: %.3g s = %.3g days\n",
                   d, todo.size(), per_sigma, per_sigma * (todo.size() - d),
                   opt.R, all_sigma, all_sigma / 86400);
            fflush(stdout);
        }
    };

    if (!opt.local) {
        // mode shared: one table, the values of sigma one after the other, each by all threads
        PairTable table(opt.R);
        for (size_t i = 0; i < todo.size(); i++) {
            search_sigma(todo[i], L, table, solutions, true);
            sigma_done();
        }
        print_huge_pages((double)table.bytes());
    } else {
        // mode local: each thread has its own table (allocated by itself, hence in its local
        // memory) and takes the values of sigma one by one from the common list
#pragma omp parallel
        {
            PairTable table(opt.R);
#pragma omp for schedule(dynamic, 1)
            for (size_t i = 0; i < todo.size(); i++) {
                search_sigma(todo[i], L, table, solutions, false);
                sigma_done();
            }
#pragma omp single
            print_huge_pages((double)table.bytes() * omp_get_num_threads());
        }
    }
    const double per_sigma = (omp_get_wtime() - t_search) / (todo.empty() ? 1 : todo.size());

    // --- Summary -----------------------------------------------------------------------------
    printf("\n  %zu solution(s) of the 4-XOR\n", solutions.size());
    bool truth_found = false;
    for (const Solution &sol : solutions) {
        bool ok = true;
        uint8_t w2_found[8] = {0}, rk5_found[8] = {0};
        printf("  solution:\n");
        for (int j = 0; j < 4; j++) {
            Candidate c = sc.from_index(sol.index[j], truth[j]);
            uint16_t rk5 = rk5_column(j, c.rk5);
            bool ok_j = c.w2 == truth[j].w2 && c.rk5 == truth[j].rk5 && c.rk4 == truth[j].rk4;
            ok = ok && ok_j;
            printf("    column %d: w2 = %04x  rk5+rc5' = %04x  coset rk4 = %x  %s\n",
                   j, c.w2, rk5, c.rk4, ok_j ? "[right]" : "[wrong]");
            set_column(w2_found, j, c.w2);
            set_column(rk5_found, j, rk5 ^ get_column(RCP_B[4], j));
        }
        printf("    w2  found %016llx  right %016llx\n", (unsigned long long)load64(w2_found),
               (unsigned long long)load64(mk + 8));
        printf("    rk5 found %016llx  right %016llx\n", (unsigned long long)load64(rk5_found),
               (unsigned long long)load64(mk + 48));
        printf("    -> %s\n", ok ? "RIGHT KEY" : "FALSE POSITIVE");
        truth_found = truth_found || ok;
    }
    printf("\n  right key found: %s   expected false positives 2^%d * 2^-%d = %.2e\n",
           truth_found ? "YES" : "NO", 4 * opt.R, NCUBES, pow(2.0, 4.0 * opt.R - NCUBES));
    printf("  total time: %.1f s\n", omp_get_wtime() - t_start);
    // one-line summary
    printf("SUMMARY R=%d mode=%s threads=%d lists_s=%.4g sigma=%zu s_per_sigma=%.6g all_2R_s=%.6g\n",
           opt.R, opt.local ? "local" : "shared", omp_get_max_threads(), t_lists, todo.size(),
           per_sigma, per_sigma * (double)(1ull << opt.R));
    return 0;
}
