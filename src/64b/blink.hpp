// Blink64b: 64-bit implementation (state = one 64-bit word, nibble n = bits 4n..4n+3) with a
// 128-bit tweak (unsigned __int128, tweak bit i = bit i of the integer).
// The only difference with Blink64a is tau = 128, so h1 = Toep(y) with y of 64 + 128 - 1 = 191 bits.
// Checked against the official test vector (Appendix F.2 of the specification), see tests.inc.
#pragma once
#include <cstdint>
#include <cstring>

namespace blink64b {

typedef uint64_t u64;
typedef uint32_t u32;
typedef uint16_t u16;
typedef uint8_t  u8;
typedef unsigned __int128 u128;

constexpr int TAU = 128;           // tweak size
constexpr int NY = 64 + TAU - 1;   // number of window coordinates of h1 (and of h2)

inline int nib(u64 x, int n) { return (int)((x >> (4 * n)) & 15); }
inline u64 setnib(u64 x, int n, u64 v) { return (x & ~(0xFULL << (4 * n))) | ((v & 15) << (4 * n)); }
inline int par(u64 x) { return __builtin_parityll(x); }

// xoshiro256** random generator (state seeded with splitmix64)
struct Rng {
    u64 s[4];
    static u64 splitmix(u64 &x) {
        u64 z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    explicit Rng(u64 seed) { for (int i = 0; i < 4; i++) s[i] = splitmix(seed); }
    static u64 rotl(u64 x, int k) { return (x << k) | (x >> (64 - k)); }
    u64 next() {
        u64 r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
        return r;
    }
    u64 below(u64 n) { return (u64)(((unsigned __int128)next() * n) >> 64); }
    u128 next128() { u128 lo = next(); return lo | ((u128)next() << 64); }
};

namespace blink {
extern const u8 SB[16];
extern const int PBOX[16];   // P: new nibble i = old nibble PBOX[i]
extern int PINV[16];         // old nibble o moves to position PINV[o]
extern u64 RC[5], RCP[5];    // rc_i = RC[i-1], rc'_i = RCP[i-1]
extern u16 S16[65536];       // S-box layer on 16 bits
extern u64 PT[8][256], PIT[8][256];

void init();

inline u64 S(u64 x) {
    return (u64)S16[x & 0xffff] | (u64)S16[(x >> 16) & 0xffff] << 16 |
           (u64)S16[(x >> 32) & 0xffff] << 32 | (u64)S16[x >> 48] << 48;
}
// MixColumns: row r is bits 16r..16r+15; output row r = sum of the three other rows
inline u64 M(u64 x) {
    u64 t = (x ^ (x >> 16) ^ (x >> 32) ^ (x >> 48)) & 0xffff;
    return x ^ (t * 0x0001000100010001ULL);
}
inline u64 P(u64 x) {
    return PT[0][x & 255] ^ PT[1][(x >> 8) & 255] ^ PT[2][(x >> 16) & 255] ^ PT[3][(x >> 24) & 255] ^
           PT[4][(x >> 32) & 255] ^ PT[5][(x >> 40) & 255] ^ PT[6][(x >> 48) & 255] ^ PT[7][x >> 56];
}
inline u64 Pi(u64 x) {
    return PIT[0][x & 255] ^ PIT[1][(x >> 8) & 255] ^ PIT[2][(x >> 16) & 255] ^ PIT[3][(x >> 24) & 255] ^
           PIT[4][(x >> 32) & 255] ^ PIT[5][(x >> 40) & 255] ^ PIT[6][(x >> 48) & 255] ^ PIT[7][x >> 56];
}

// Encryption: k[0] = w1, k[1] = w2, k[1+i] = rk_i; h1 = h1(t), h2 = h2(t) for the tweak t
inline u64 enc(u64 x, const u64 k[7], u64 h1, u64 h2) {
    x ^= k[0];
    x = P(M(S(x)) ^ k[2] ^ RC[0]);
    x = P(M(S(x)) ^ k[3] ^ RC[1]);
    x = P(M(S(x)) ^ h1);
    x = P(M(S(x)) ^ k[4] ^ RC[2]);
    x = P(M(S(x)) ^ k[5] ^ RC[3]);
    x = P(M(S(x)) ^ k[6] ^ RC[4]);
    x = S(M(S(x)) ^ h1 ^ h2);
    x = S(M(Pi(x) ^ k[2] ^ RCP[0]));
    x = S(M(Pi(x) ^ k[3] ^ RCP[1]));
    x = S(M(Pi(x) ^ k[4] ^ RCP[2]));
    x = S(M(Pi(x) ^ h2));
    x = S(M(Pi(x) ^ k[5] ^ RCP[3]));
    x = S(M(Pi(x) ^ k[6] ^ RCP[4]));
    return x ^ k[1];
}

// bit i of the master key (i = 64 * block + position), blocks: w1, w2, rk1, ..., rk5
inline int kbit(const u64 k[7], int i) { return (int)((k[i >> 6] >> (i & 63)) & 1); }
// window coordinates: y_i = k'[i] = k[11 i mod 448]; h1 uses i = 0..190, h2 uses i = 191..381
inline int ybit1(int i) { return (11 * i) % 448; }
inline int ybit2(int i) { return (11 * (NY + i)) % 448; }
// columns of the Toeplitz matrices (s = 0..127): col[s] bit r = y_{63 - r + s}
void hcols(const u64 k[7], u64 c1[TAU], u64 c2[TAU]);
}  // namespace blink

// fast evaluation of x -> H x with one table per byte of x (x on 128 bits)
struct HTab {
    u64 t[16][256];
    void build(const u64 col[TAU]) {
        for (int b = 0; b < 16; b++)
            for (int v = 0; v < 256; v++) {
                u64 z = 0;
                for (int i = 0; i < 8; i++) if ((v >> i) & 1) z ^= col[8 * b + i];
                t[b][v] = z;
            }
    }
    u64 operator()(u128 x) const {
        u64 r = 0;
        for (int b = 0; b < 16; b++) r ^= t[b][(int)(x >> (8 * b)) & 255];
        return r;
    }
};
}  // namespace blink64b
