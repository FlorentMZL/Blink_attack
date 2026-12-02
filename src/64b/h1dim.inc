// h1dim.inc (Blink64b) -- bits of h1 determined by the tweak collisions (Section 6.2, Figure 3)
// in the AVERAGE case: w2 and rk5 are only known up to the classes found by Section 4.
//
//   ./blink_attack --variant b --step h1dim [--seed 12] [--count 10000] [--nmax 12]
//                  [--threads T] [--ss_log 8] [--tex FILE]
//
// Computed with the code of the attack (attack.cpp is included, not modified):
//   * key drawn in WK exactly as --step full does (key idx from splitmix(seed ^ idx));
//   * Sections 4, 5.1 and 5.2 executed for real (Section 4 on lists of 2^ss_log elements, which
//     does not change its output). A = product over the columns of the affine spans of the
//     candidates for (Col_j(w1), Col_j(rk1)), as a space of key differences;
//   * unknowns (key differences): A, the window coordinates of rk2, rk3 in K^16, rk4 in
//     K^16 (rk4 is known modulo K^16 after Section 4), and
//     -- unlike a count where w2 and rk5 are fully known -- the directions of rk5 and w2 left free by
//     Section 4 (rk5 mod K where A[p] = 1; w2 mod K where B[p] = 1, free where B[p] = 2),
//     restricted to the window;
//   * collisions v drawn uniformly in {v : h1(v) in U} (Hint::collision, as in --step full).
// For n = 0..nmax collisions, Sol_n = differences in span(unknowns) satisfying the equations
// h1(v_i) = 0 mod U of the first n collisions, and
//   sol = dim Sol_n, h1 = dim of its projection on the window coordinates (set of matrices h1),
//   proj = dim of its projection on (w1, rk1), out = sol - h1, win = proj - out,
//   det = (number of window coordinates) - h1   (bits of h1 determined).
// Also b = number of unknowns coming from w2 and rk5 (window coordinates left free by
// Section 4). Averages over the keys where Sections 4-5.2 keep the right key.
// (Included by variant.cpp inside the namespace of the variant, after attack.cpp.)

#ifndef H1DIM_PREFIX
#define H1DIM_PREFIX "h1dimbavg"
#endif
typedef u128 Twk;                  // Blink64b: 128-bit tweaks
constexpr int NWIN = NY;           // window coordinates (191)
constexpr int TW_BITS = 128;
static inline Twk draw_collision(const Oracle &O, Rng &R) { return Hint::collision(O, R); }
static inline u64 h1_apply(const u64 *cols, Twk v) {
    u64 h = 0;
    for (Twk x = v; x; x &= x - 1) h ^= cols[ctz128(x)];
    return h;
}

constexpr int NMAXC = 16;
typedef std::bitset<448> KeyVec;
typedef std::bitset<45 * NMAXC + 448> Row;  // [syndromes of the collisions | projection]

static int gf2_rank(std::vector<Row> v) {
    int r = 0;
    const int N = (int)Row().size();
    for (int c = 0; c < N && r < (int)v.size(); c++) {
        int i = r;
        while (i < (int)v.size() && !v[i][c]) i++;
        if (i == (int)v.size()) continue;
        std::swap(v[i], v[r]);
        for (size_t k = 0; k < v.size(); k++)
            if ((int)k != r && v[k][c]) v[k] ^= v[r];
        r++;
    }
    return r;
}
struct KBasis {  // echelon basis of key differences
    std::vector<KeyVec> rows; std::vector<int> lead;
    bool add(KeyVec d) {
        for (size_t k = 0; k < rows.size(); k++) if (d[lead[k]]) d ^= rows[k];
        for (int b = 0; b < 448; b++) if (d[b]) { rows.push_back(d); lead.push_back(b); return true; }
        return false;
    }
};

struct KeyStats {
    bool kept = false;
    int lost_at = 0;  // 4, 5 (Section where the right key was lost)
    int dimA = 0, b = 0, nfree = 0;
    std::vector<int> sol, h1, proj, out, win, det;
};

static KeyStats one_key(u64 seed, long idx, const Params &P, int nmax) {
    KeyStats S;
    u64 s = seed ^ (u64)idx;
    Rng R(Rng::splitmix(s));
    Key key = random_weak_key(R);
    Oracle O(key);
    AttackState st;
    Result res;
    if (!section4(O, R, P, st, res) || !res.s1_ok) { S.lost_at = 4; return S; }
    if (!section5_1(O, R, P, st, res) || !section5_2(O, R, P, st, res) || !res.s3_ok) { S.lost_at = 5; return S; }
    S.kept = true;
    std::vector<char> inwin(448, 0);
    for (int b : WIN) inwin[b] = 1;
    auto window_part = [&](const KeyVec &d) { KeyVec w; for (int b : WIN) if (d[b]) w[b] = 1; return w; };
    // A: affine span of the candidates of each column
    KBasis A;
    for (int cc = 0; cc < 4; cc++)
        for (auto &c : st.cols[cc]) {
            KeyVec d;
            for (int k = 0; k < 4; k++) {
                int n = 4 * k + cc;
                int dw = col_nib(c.w, k) ^ col_nib(st.cols[cc][0].w, k), dr = col_nib(c.r, k) ^ col_nib(st.cols[cc][0].r, k);
                for (int t = 0; t < 4; t++) {
                    if ((dw >> t) & 1) d[4 * n + t] = 1;
                    if ((dr >> t) & 1) d[128 + 4 * n + t] = 1;
                }
            }
            A.add(d);
        }
    S.dimA = (int)A.rows.size();
    std::vector<KeyVec> D(A.rows.begin(), A.rows.end());
    auto gen = [&](int blk, int p, int g) {  // generator g on nibble p of block blk, window bits only
        KeyVec d;
        for (int t = 0; t < 4; t++) if ((g >> t) & 1) { int b = 64 * blk + 4 * p + t; if (inwin[b]) d[b] = 1; }
        return d;
    };
    KBasis F;  // rk2 window bits; rk3 in rc3' + K^16; rk4 mod K^16 (known after Section 4)
    for (int b : WIN) if ((b >> 6) == 3) { KeyVec d; d[b] = 1; F.add(d); }
    for (int p = 0; p < 16; p++) for (int g : {0x7, 0x8}) {
        KeyVec d = gen(4, p, g); if (d.any()) F.add(d);
        KeyVec e = gen(5, p, g); if (e.any()) F.add(e);
    }
    S.nfree = (int)F.rows.size();
    for (auto &d : F.rows) D.push_back(d);
    KBasis C;  // average case: directions of rk5 and w2 left free by Section 4
    for (int p = 0; p < 16; p++) {
        if (st.A[p]) for (int g : {0x7, 0x8}) { KeyVec d = gen(6, p, g); if (d.any()) C.add(d); }
        if (st.B[p] == 1) for (int g : {0x7, 0x8}) { KeyVec d = gen(1, p, g); if (d.any()) C.add(d); }
        if (st.B[p] == 2) for (int t = 0; t < 4; t++) { KeyVec d = gen(1, p, 1 << t); if (d.any()) C.add(d); }
    }
    S.b = (int)C.rows.size();
    for (auto &d : C.rows) D.push_back(d);
    // collisions and syndromes
    std::vector<Twk> vs;
    for (int i = 0; i < nmax; i++) vs.push_back(draw_collision(O, R));
    const int nD = (int)D.size();
    std::vector<Row> syn(nD), ywin(nD), pw(nD);
    for (int i = 0; i < nD; i++) {
        for (int k = 0; k < nmax; k++) {
            u64 h = 0;
            for (int b : WIN) if (D[i][b]) h ^= h1_apply(H1_OF_BIT[b], vs[k]);
            u64 p = projU(h);
            for (int t = 0; t < 45; t++) if ((p >> t) & 1) syn[i][45 * k + t] = 1;
        }
        for (int b : WIN) if (D[i][b]) ywin[i][45 * NMAXC + b] = 1;
        for (int b = 0; b < 64; b++) { if (D[i][b]) pw[i][45 * NMAXC + b] = 1; if (D[i][128 + b]) pw[i][45 * NMAXC + 64 + b] = 1; }
    }
    for (int n = 0; n <= nmax; n++) {
        Row mask;
        for (int t = 0; t < 45 * n; t++) mask[t] = 1;
        std::vector<Row> s0(nD), sy(nD), sp(nD);
        for (int i = 0; i < nD; i++) { s0[i] = syn[i] & mask; sy[i] = s0[i] | ywin[i]; sp[i] = s0[i] | pw[i]; }
        int rs = gf2_rank(s0), ry = gf2_rank(sy), rp = gf2_rank(sp);
        int sol = nD - rs, h1 = ry - rs, proj = rp - rs;
        S.sol.push_back(sol); S.h1.push_back(h1); S.proj.push_back(proj);
        S.out.push_back(sol - h1); S.win.push_back(proj - (sol - h1)); S.det.push_back(NWIN - h1);
    }
    (void)window_part;
    return S;
}

// --step h1dim: n = 0..nmax collisions on nkeys keys (key idx = 0..nkeys-1 of the seed).
static int h1dim_run(u64 seed, long nkeys, int nmax, int threads, int ss_log, const char *texf) {
    Params P;
    P.ss_log = ss_log;
    if (nmax > NMAXC) { fprintf(stderr, "nmax must be <= %d\n", NMAXC); return 1; }
#ifdef _OPENMP
    if (threads > 0) omp_set_num_threads(threads);
#endif
    attack_init();
    std::vector<KeyStats> R(nkeys);
    time_t t0 = time(nullptr);
#pragma omp parallel for schedule(dynamic, 1)
    for (long k = 0; k < nkeys; k++) R[k] = one_key(seed, k, P, nmax);
    long kept = 0, lost4 = 0, lost5 = 0;
    for (auto &s : R) { kept += s.kept; lost4 += s.lost_at == 4; lost5 += s.lost_at == 5; }
    printf("%ld keys in %ld s: %ld kept, %ld lost in Section 4, %ld lost in Section 5\n", nkeys,
           (long)(time(nullptr) - t0), kept, lost4, lost5);
    const char *F[6] = {"sol", "h1", "proj", "out", "win", "det"};
    std::vector<std::array<double, 6>> sum(nmax + 1);
    std::vector<std::array<int, 6>> mn(nmax + 1), mx(nmax + 1);
    for (int n = 0; n <= nmax; n++) for (int f = 0; f < 6; f++) { sum[n][f] = 0; mn[n][f] = 1 << 30; mx[n][f] = -1; }
    double sb = 0, sA = 0; int bmin = 1 << 30, bmax = -1;
    for (auto &s : R) {
        if (!s.kept) continue;
        sb += s.b; sA += s.dimA; bmin = std::min(bmin, s.b); bmax = std::max(bmax, s.b);
        for (int n = 0; n <= nmax; n++) {
            int v[6] = {s.sol[n], s.h1[n], s.proj[n], s.out[n], s.win[n], s.det[n]};
            for (int f = 0; f < 6; f++) { sum[n][f] += v[f]; mn[n][f] = std::min(mn[n][f], v[f]); mx[n][f] = std::max(mx[n][f], v[f]); }
        }
    }
    printf("b (unknowns from w2, rk5): %.2f on average [%d, %d]; dim A %.2f\n", sb / kept, bmin, bmax, sA / kept);
    for (int n = 0; n <= nmax; n++) {
        printf("n = %2d:", n);
        for (int f = 0; f < 6; f++) printf("  %s %.2f [%d,%d]", F[f], sum[n][f] / kept, mn[n][f], mx[n][f]);
        printf("\n");
    }
    const int floor_dim = mn[nmax][1];
    std::vector<long> atfloor(nmax + 1, 0);
    for (int n = 0; n <= nmax; n++) for (auto &s : R) if (s.kept && s.h1[n] <= floor_dim) atfloor[n]++;
    printf("floor of dim h1: %d; keys at the floor after n collisions:", floor_dim);
    for (int n = 0; n <= nmax; n++) printf(" %d:%ld", n, atfloor[n]);
    printf("\n");
    if (texf) {
        FILE *f = fopen(texf, "w");
        if (!f) { perror(texf); return 2; }
        const char *Pf = H1DIM_PREFIX;
        char date[32];
        time_t now = time(nullptr);
        strftime(date, sizeof date, "%Y-%m-%d", localtime(&now));
        fprintf(f, "%% GENERATED FILE -- DO NOT EDIT.\n%% Produced by ./blink_attack --variant %s --step h1dim --seed %llu --count %ld --nmax %d --ss_log %d --tex <file>.\n",
                NWIN == 127 ? "a" : "b", (unsigned long long)seed, nkeys, nmax, P.ss_log);
        fprintf(f, "%% Average case: w2 and rk5 known up to the classes of Section 4 (see src/64b/h1dim.inc).\n");
        fprintf(f, "\\setresult{%s.drawn}{%ld}\n\\setresult{%s.keys}{%ld}\n\\setresult{%s.lost}{%ld}\n", Pf, nkeys, Pf, kept, Pf, lost4 + lost5);
        fprintf(f, "\\setresult{%s.seed}{%llu}\n\\setresult{%s.floor}{%d}\n", Pf, (unsigned long long)seed, Pf, floor_dim);
        fprintf(f, "\\setresult{%s.b}{%.2f}\n\\setresult{%s.bmin}{%d}\n\\setresult{%s.bmax}{%d}\n", Pf, sb / kept, Pf, bmin, Pf, bmax);
        fprintf(f, "\\setresult{%s.dimA}{%.2f}\n", Pf, sA / kept);
        for (int n = 0; n <= nmax; n++) fprintf(f, "\\setresult{%s.atfloor%d}{%ld}\n", Pf, n, atfloor[n]);
        for (int n = 0; n <= nmax; n++)
            for (int fi = 0; fi < 6; fi++) {
                fprintf(f, "\\setresult{%s.%s%d}{%.2f}\n", Pf, F[fi], n, sum[n][fi] / kept);
                fprintf(f, "\\setresult{%s.%smin%d}{%d}\n", Pf, F[fi], n, mn[n][fi]);
                fprintf(f, "\\setresult{%s.%smax%d}{%d}\n", Pf, F[fi], n, mx[n][fi]);
            }
        fprintf(f, "\\setresult{%s.date}{%s}\n", Pf, date);
        fclose(f);
        printf("wrote %s\n", texf);
    }
    return 0;
}
