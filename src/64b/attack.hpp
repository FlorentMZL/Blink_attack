// Full master-key recovery attack on Blink64b (128-bit tweak) in the weak-key setting,
// following the paper "Practical Master-Key Recovery against Blink64 in the Weak-Key Setting"
// section by section.
//
// Differences with ../64a (Section 6 of the paper):
//   - h1 = Toep(y) with 191 window coordinates; tweaks and collisions v live in F_2^128;
//   - the conditions defining WK link window coordinates (11 relations: 6 inside rk1, 4 inside
//     rk3, 1 inside rk5). In Section 6.2, rk3 is therefore parametrised as rc3' + <0x7, 0x8>
//     on each nibble (76 unknowns for rk2, rk3, rk4 instead of 80);
//   - one direction of h1 is never determined by the collisions (bit 3 of rk3[7] = y_189,
//     which only acts on nibble 0 of h1(v), free in U). These "invisible" directions (image
//     inside U) are computed: collisions are added until h1 is determined UP TO THEM.
//     Section 7 does not depend on them (h1(u) in Delta + U is unchanged), and they stay
//     unknown until the final exhaustive search.
//
// Strict separation of roles:
//   - Oracle : holds the secret key. The attack only talks to it through enc(m, t), and every
//              call is counted.
//   - Hint   : the ONLY helps the attack receives. They are explicit and counted:
//       * Schroeppel-Shamir (Section 4): the lists L_j are random sub-lists of the true lists
//         (2^ss_log elements instead of 2^29.28), completed with the right element. The 4-XOR
//         algorithm itself runs in full;
//       * h1 collisions (Section 6): a tweak difference v such that h1(v) is in U is handed
//         over (instead of a 2^24-tweak birthday search). The collision is then checked with
//         the oracle on ell3 plaintexts. As in the paper, collisions are added until h1 is
//         determined. With Params::coll_search = 1 (--collisions search), this hint is not
//         used: the collisions come from the real birthday search of Section 6.1
//         (CollisionSearch, ../common/collision_search.inc);
//       * final exhaustive search: if the remaining affine space has dimension d > bf_log,
//         d - bf_log free coordinates are set to their true value (otherwise the search is
//         fully honest).
//   - Judge  : compares the output of each step with the true key, for statistics only. The
//              attack never reads its verdicts.
//
// Sections (numbering of the paper): 4 (rk4, rk5, w2), 5.1 (w1), 5.2 (rk1), 6 (h1),
// 7 (rk2; u_delta is drawn at random among the solutions of h1(u) in Delta(delta) + U), then
// the exhaustive search. For historical reasons, the fields s2, s3, s8, s9 of Result (and of
// the CSV) refer to Sections 5.1, 5.2, 6 and 7.
#pragma once
#include "blink.hpp"
#include <array>
#include <string>
#include <vector>

namespace blink64b {

// Master key, as seven 64-bit blocks.
struct Key {
    u64 k[7];  // w1, w2, rk1, rk2, rk3, rk4, rk5
};
// Uniform key of WK: rk1 + rc1', rk3 + rc3' and rk5 + rc5 in K^16, everything else uniform.
Key random_weak_key(Rng &r);

// Encryption oracle under a secret key.
class Oracle {
public:
    explicit Oracle(const Key &key);
    u64 enc(u64 m, u128 t) { ++nq; return blink::enc(m, key_.k, h1_(t), h2_(t)); }
    // Same, not counted: for the multithreaded collision search, which adds its queries to nq.
    u64 enc_uncounted(u64 m, u128 t) const { return blink::enc(m, key_.k, h1_(t), h2_(t)); }
    long nq = 0;  // number of queries so far
private:
    friend class Hint;
    friend class Judge;
    Key key_;
    u64 c1_[TAU], c2_[TAU];  // columns of the Toeplitz matrices h1, h2
    HTab h1_, h2_;
};

// Observable G(E~) of Section 4 (known up to a key-dependent constant), rebuilt from the
// output of Section 4. It splits as a sum of four functions of the columns of the ciphertext.
struct Obs {
    std::vector<u8> tab;  // 4 tables of 65536 entries, one per column
    Obs() : tab(4 * 65536) {}
    int operator()(u64 c) const;
};

struct Params {
    int ell1 = 128;     // Section 4  : number of tweak cubes (the lists hold ell1-bit words)
    int ss_log = 13;    // Section 4  : log2 of the size of each (helped) list
    int ell2 = 30;      // Section 5.2: number of structures per guess
    int ell3 = 80;      // Section 6  : number of plaintexts used to check a collision
    int ncoll = 3;      // Section 6  : initial number of collisions (more if h1 is not determined)
    int ell4 = 48;      // Section 7  : number of pairs per nibble position
    int bf_log = 24;    // final search: at most 2^bf_log keys per candidate (help beyond that)
    int w1_maxrounds = 3000;  // Section 5.1: give up after this many filtering rounds
    // Section 6.1: 0 = each collision is handed over by the Hint (default, as in Section 8 of
    // the paper); 1 = real birthday search on random tweaks (CollisionSearch), at most
    // 2^coll_log tweaks per key, on coll_threads threads.
    int coll_search = 0;
    int coll_log = 25;
    int coll_threads = 1;
};

// Everything that is written in one CSV line.
struct Result {
    long idx = 0;
    // Section 4
    int s1_ok = 0, s1_sol = 0; double s1_bits = 0; double s1_listlog = 0;
    // Section 5.1
    int s2_ok = 0; long s2_q = 0;
    long s2_fst = 0, s2_snd = 0;     // structures of the two steps of Section 5.1, column 0
    // Section 5.2
    int s3_ok = 0; long s3_q = 0; double s3_logc = 0; int s3_ncol[4] = {0, 0, 0, 0};
    // Section 6
    int s8_ok = 0, s8_coll = 0, s8_rej = 0, s8_free = 0, s8_inv = 0; long s8_cand = 0, s8_q = 0;
    long s8_tw = 0;       // tweaks drawn by the collision search (0 if the collisions are given)
    // Section 7
    int s9_ok = 0, s9_surv = 0; long s9_q = 0;
    // final exhaustive search
    int d = -1, bf_n = 0, bf_help = 0, found = 0; long bf_tested = 0;
    int bits_known = 0;   // 448 - d
    long total_q = 0;
    double t1 = 0, t2 = 0, t3 = 0, t8 = 0, t9 = 0, tbf = 0, ttot = 0;  // seconds per step
    std::string fail;     // step at which the attack stopped (empty if the key was found)
};

void attack_init();                                  // must be called once before anything else
Result run_key(u64 seed, long idx, const Params &P);  // draws a key from `seed` and attacks it
std::string csv_header();
std::string csv_line(const Result &r);
// The CSV columns as (name, value) pairs, in the order of csv_header().
std::vector<std::pair<std::string, std::string>> csv_fields(const Result &r);

// --- exported for tests.inc ---
namespace att {
extern u8 G16[65536], CLS[16];
extern const u8 KEL[4];
u16 col16(u64 x, int j);
u16 M16(u16 y);
int gfun(int x);
int ffun(int x);
void obs_from_elements(Obs &o, const u16 a[4], const u16 b[4], const u16 c[4]);
void true_elements(const Key &k, u16 a[4], u16 b[4], u16 c[4]);
double list_size_log2(int j);
int ocls(int j, int r);
std::vector<u64> U_basis();
extern std::vector<int> WIN;
}  // namespace att
}  // namespace blink64b
