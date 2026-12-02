// Tests of the Blink64b implementation and of the attack.
//   ./blink_attack --variant b --step selftest
// (official test vector of the specification, U, Im(h1) + U = F_2^64 on 10 000 keys, Section 4,
// and the full attack on 3 keys)
// (Included by variant.cpp inside the namespace of the variant, after attack.cpp.)

static int nfail = 0;  // failures of --step selftest
static void check(int ok, const char *what) {
    printf("  [%s] %s\n", ok ? " OK " : "FAIL", what);
    if (!ok) nfail++;
}
static u64 hex64(const char *h) { return strtoull(h, 0, 16); }

// Rank over F_2 of a family of 64-bit vectors.
static int rank_f2(std::vector<u64> v) {
    int r = 0;
    for (int c = 63; c >= 0; c--) {
        size_t i = r;
        while (i < v.size() && !((v[i] >> c) & 1)) i++;
        if (i == v.size()) continue;
        std::swap(v[i], v[r]);
        for (size_t q = 0; q < v.size(); q++) if ((int)q != r && ((v[q] >> c) & 1)) v[q] ^= v[r];
        r++;
    }
    return r;
}
// Proposition 9: number of keys of WK, out of n drawn with the generator seeded by seed,
// for which Im(h1) + U = F_2^64 (h1 has ncols columns).
static int count_imU(const std::vector<u64> &U, int n, u64 seed, int ncols) {
    Rng R(seed);
    int ok = 0;
    for (int it = 0; it < n; it++) {
        Key K = random_weak_key(R);
        u64 a1[128], a2[128];
        blink::hcols(K.k, a1, a2);
        std::vector<u64> v(a1, a1 + ncols);
        v.insert(v.end(), U.begin(), U.end());
        ok += rank_f2(v) == 64;
    }
    return ok;
}

// Observable computed directly with the true key (partial decryption of Section 4).
static int obs_direct(const Key &k, u64 c) {
    using namespace blink;
    u64 x = M(S(c ^ k.k[1])) ^ k.k[6] ^ RCP[4];
    x = M(S(P(x))) ^ k.k[5] ^ RCP[3];
    int s = 0;
    for (int n = 0; n < 16; n++) s ^= att::gfun(nib(x, n));
    return s;
}

// --step selftest
static int selftest_run() {
    attack_init();
    printf("Blink64b\n");
    {  // test vector of Appendix F.2 of the specification
        const char *KS = "d6a102d888a467e4d1d7dec33a246943e07c1dc6f302c57e762c2df9de6f0d21"
                         "6dd387874a0b52ce3022e0ad78c78a0697779021b38e7fa1";
        u64 k[7];
        int L = (int)strlen(KS);
        for (int j = 0; j < 7; j++) {  // the key is written rk5 || ... || w1, most significant first
            char b[17];
            memcpy(b, KS + L - 16 * (j + 1), 16);
            b[16] = 0;
            k[j] = hex64(b);
        }
        u64 c1[TAU], c2[TAU];
        blink::hcols(k, c1, c2);
        HTab H1, H2;
        H1.build(c1);
        H2.build(c2);
        u128 t = ((u128)0x0123456789abcdefULL << 64) | 0x0123456789abcdefULL;
        u64 c = blink::enc(0, k, H1(t), H2(t));
        check(c == 0x743e142f17caaae1ULL, "official test vector (Appendix F.2)");
    }
    printf("Section 6: U\n");
    {
        auto U = att::U_basis();
        check(U.size() == 19, "dim U = 19");
        // Proposition 8: nibbles outside {0,1,2,6,7,13} are 0, nibbles 1 and 13 are
        // in K, and their sum is in {0x0, 0x8}
        auto inUexp = [](u64 d) {
            for (int j = 0; j < 16; j++)
                if (j != 0 && j != 1 && j != 2 && j != 6 && j != 7 && j != 13 && nib(d, j)) return 0;
            if (att::CLS[nib(d, 1)] || att::CLS[nib(d, 13)]) return 0;
            int s = nib(d, 1) ^ nib(d, 13);
            return (s == 0 || s == 8) ? 1 : 0;
        };
        int ok = 1;
        for (u64 b : U) ok &= inUexp(b);
        check(ok, "the computed basis satisfies Proposition 8 (same dimension, hence same space)");
        // window: 191 coordinates, spread over the blocks as stated in Section 6.2
        int nb[7] = {0, 0, 0, 0, 0, 0, 0};
        for (int b : att::WIN) nb[b >> 6]++;
        printf("  window bits per block (w1 w2 rk1 rk2 rk3 rk4 rk5): %d %d %d %d %d %d %d (paper: 29 30 29 29 28 23 23)\n",
               nb[0], nb[1], nb[2], nb[3], nb[4], nb[5], nb[6]);
        check(att::WIN.size() == 191 && nb[0] == 29 && nb[1] == 30 && nb[2] == 29 && nb[3] == 29 && nb[4] == 28 &&
                  nb[5] == 23 && nb[6] == 23, "191 window coordinates, spread as in the paper");
        // relations of WK between window coordinates: nibbles of rk1, rk3, rk5 holding at least
        // two of the bits 0, 1, 2 (which are equal up to a constant when the nibble is in K + c)
        int rel[7] = {0, 0, 0, 0, 0, 0, 0};
        for (int blk : {2, 4, 6})
            for (int n = 0; n < 16; n++) {
                int c = 0;
                for (int t = 0; t < 3; t++)
                    for (int b : att::WIN) if (b == 64 * blk + 4 * n + t) c++;
                if (c >= 2) rel[blk] += c - 1;
            }
        printf("  WK relations inside the window: rk1 %d, rk3 %d, rk5 %d (paper: 6, 4, 1)\n", rel[2], rel[4], rel[6]);
        check(rel[2] == 6 && rel[4] == 4 && rel[6] == 1, "11 WK relations between window coordinates");
        // y_189 = bit 3 of rk3[7], and its matrix only acts on nibble 0 of h1(v) (free in U)
        int b189 = blink::ybit1(189);
        u64 k[7] = {0, 0, 0, 0, 0, 0, 0}, c1[TAU], c2[TAU];
        k[b189 >> 6] = 1ULL << (b189 & 63);
        blink::hcols(k, c1, c2);
        int only0 = 1;
        for (int j = 0; j < TAU; j++) if (c1[j] & ~0xFULL) only0 = 0;
        check(b189 == 64 * 4 + 4 * 7 + 3 && only0, "y_189 = bit 3 of rk3[7], only acts on nibble 0 of h1(v)");
        // Im(h1) + U = F_2^64 (Proposition 9)
        int nim = count_imU(U, 10000, 4242, TAU);
        printf("  Im(h1) + U = F_2^64 for %d of 10000 keys of WK\n", nim);
        check(nim == 10000, "Im(h1) + U = F_2^64 for 10000 keys of WK (Proposition 9)");
    }
    printf("Section 4\n");
    {
        Rng R(777);
        int okdec = 1, okcube = 1;
        double s = 0;
        int nk = 50;
        for (int it = 0; it < nk; it++) {
            Key K = random_weak_key(R);
            u16 a[4], b[4], c[4];
            att::true_elements(K, a, b, c);
            Obs o;
            att::obs_from_elements(o, a, b, c);
            int d0 = -1;  // the column decomposition must equal the direct observable up to a constant
            for (int i = 0; i < 2000; i++) {
                u64 cc = R.next();
                int d = o(cc) ^ obs_direct(K, cc);
                if (d0 < 0) d0 = d; else if (d != d0) okdec = 0;
            }
            Oracle O(K);
            for (int i = 0; i < 20; i++) {  // Proposition 2
                u64 m = R.next();
                u128 off = R.next128(), bs[4];
                for (int t = 0; t < 4; t++) bs[t] = R.next128();
                int sum = 0;
                for (int t = 0; t < 16; t++) {
                    u128 tw = off;
                    for (int q = 0; q < 4; q++) if ((t >> q) & 1) tw ^= bs[q];
                    sum ^= o(O.enc(m, tw));
                }
                if (sum) okcube = 0;
            }
            for (int j = 0; j < 4; j++) s += att::list_size_log2(j);
        }
        check(okdec, "sum_j G_j(Col_j(c)) = G(E~) up to a constant (50 keys, 2000 ciphertexts)");
        check(okcube, "zero sum over 4-dimensional tweak cubes (Proposition 2)");
        printf("  average log2 |L_j| = %.2f (paper: 29.28)\n", s / (4 * nk));
    }
    printf("Full attack (3 keys, lists of 2^10, exhaustive search <= 2^20)\n");
    {
        Params P;
        P.ss_log = 10;
        P.bf_log = 20;
        int nf = 0;
        for (int i = 0; i < 3; i++) {
            Result r = run_key(1000 + i, i, P);
            printf("  %s\n", csv_line(r).c_str());
            nf += r.found;
        }
        check(nf == 3, "the 3 master keys are recovered");
    }
    printf("\n%s (%d failure(s))\n", nfail ? "SOME TESTS FAIL" : "ALL TESTS PASS", nfail);
    return nfail != 0;
}
