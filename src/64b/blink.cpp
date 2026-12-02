#include "blink.hpp"

namespace blink64b {

namespace blink {
const u8 SB[16] = {0x1, 0x0, 0x9, 0x3, 0x8, 0x5, 0xe, 0x7, 0x4, 0x2, 0xc, 0xb, 0xa, 0xf, 0x6, 0xd};
const int PBOX[16] = {0, 5, 11, 10, 1, 6, 4, 13, 2, 12, 9, 15, 3, 7, 14, 8};
int PINV[16];

// Round constants (Appendix D of the specification), byte 0 = least significant.
static const u8 RCB[5][8] = {
    {0x44, 0x73, 0x70, 0x03, 0x2e, 0x8a, 0x19, 0x13},
    {0x89, 0x6c, 0x4e, 0xec, 0x98, 0xfa, 0x2e, 0x08},
    {0x6c, 0x0c, 0xe9, 0x34, 0xcf, 0x66, 0x54, 0xbe},
    {0x17, 0x09, 0x47, 0xb5, 0xb5, 0xd5, 0x84, 0x3f},
    {0xac, 0xb5, 0xdf, 0x98, 0xa6, 0x0b, 0x31, 0xd1}};
static const u8 RCPB[5][8] = {
    {0x58, 0xb6, 0x8e, 0x72, 0x8f, 0x74, 0x95, 0x0d},
    {0xb5, 0x59, 0x5a, 0xc2, 0x1d, 0xa4, 0x54, 0x7b},
    {0xf0, 0x85, 0x60, 0x28, 0x23, 0xb0, 0xd1, 0xc5},
    {0x0e, 0x18, 0x3a, 0x60, 0xb0, 0xdc, 0x79, 0x8e},
    {0x27, 0x4b, 0x31, 0xbd, 0xc1, 0x77, 0x15, 0xd7}};

u64 RC[5], RCP[5];
u16 S16[65536];
u64 PT[8][256], PIT[8][256];

void init() {
    static bool done = false;
    if (done) return;
    done = true;
    for (int i = 0; i < 16; i++) PINV[PBOX[i]] = i;
    for (int r = 0; r < 5; r++) {
        RC[r] = RCP[r] = 0;
        for (int b = 0; b < 8; b++) { RC[r] |= (u64)RCB[r][b] << (8 * b); RCP[r] |= (u64)RCPB[r][b] << (8 * b); }
    }
    for (int x = 0; x < 65536; x++)
        S16[x] = (u16)(SB[x & 15] | SB[(x >> 4) & 15] << 4 | SB[(x >> 8) & 15] << 8 | SB[x >> 12] << 12);
    for (int b = 0; b < 8; b++)
        for (int v = 0; v < 256; v++) {
            int o0 = 2 * b, o1 = 2 * b + 1;
            PT[b][v] = ((u64)(v & 15) << (4 * PINV[o0])) | ((u64)(v >> 4) << (4 * PINV[o1]));
            PIT[b][v] = ((u64)(v & 15) << (4 * PBOX[o0])) | ((u64)(v >> 4) << (4 * PBOX[o1]));
        }
}

void hcols(const u64 k[7], u64 c1[TAU], u64 c2[TAU]) {
    int y1[NY], y2[NY];
    for (int i = 0; i < NY; i++) { y1[i] = kbit(k, ybit1(i)); y2[i] = kbit(k, ybit2(i)); }
    for (int s = 0; s < TAU; s++) {
        c1[s] = c2[s] = 0;
        for (int r = 0; r < 64; r++) {
            if (y1[63 - r + s]) c1[s] |= 1ULL << r;
            if (y2[63 - r + s]) c2[s] |= 1ULL << r;
        }
    }
}
}  // namespace blink
}  // namespace blink64b
