// =====================================================================================
// Command-line modes (--step): the whole attack, or the sections one by one.
// =====================================================================================
// Included by 64a/variant.cpp and 64b/variant.cpp inside the namespace of the variant, after
// attack.cpp, h1dim.inc and tests.inc.
//
// --step full : the whole attack of Section 8 (run_key: Sections 4, 5.1, 5.2, 6.2, 7 and the
//               final exhaustive search), one CSV line per key (columns described in README.md).
// --step X    : stops after step X. The steps before X are handled as follows:
//               * Section 4 (except for --step 4): its output, a single value (the classes of
//                 rk4, rk5, w2 and the observable G), is computed from the right elements
//                 a_j, b_j, c_j. This is what Section 4 returns when it succeeds, i.e. for all the
//                 keys of our runs;
//               * Section 5.1 (for X >= 5.2): its output, the cosets Col_j(w1) + V_4, is taken
//                 from the key;
//               * Sections 5.2, 6.2 and 7 are run, as their outputs are lists of candidates.
//               Only the columns of the steps that were run are written.
// --step 6.1  : the real collision search alone (Section 4 given), --ncoll collisions per key;
//               one line per collision with the number of tweaks drawn and the time.
enum Step { ST_4, ST_51, ST_52, ST_61, ST_62, ST_7, ST_BF, ST_FULL };

static int step_of(const std::string &s) {
    if (s == "4") return ST_4;
    if (s == "5.1") return ST_51;
    if (s == "5.2") return ST_52;
    if (s == "6.1") return ST_61;
    if (s == "6.2") return ST_62;
    if (s == "7") return ST_7;
    if (s == "bf") return ST_BF;
    if (s == "full") return ST_FULL;
    return -1;
}

static Params params_of(const Options &o) {
    Params P;
    P.ell1 = o.ell1;
    if (o.ss_log >= 0) P.ss_log = o.ss_log;
    P.ell2 = o.ell2;
    P.ell3 = o.ell3;
    P.ncoll = o.ncoll;
    P.ell4 = o.ell4;
    P.bf_log = o.bf_log;
    P.w1_maxrounds = o.w1_maxrounds;
    P.coll_search = o.search ? 1 : 0;
    P.coll_log = o.coll_log;
    P.coll_threads = o.threads;
    return P;
}

// Is the CSV column `name` written for this step?
static bool column_kept(const std::string &name, int step) {
    if (step == ST_FULL) return true;
    if (name == "idx" || name == "fail" || name == "total_q" || name == "ttot") return true;
    auto pre = [&](const char *p) { return name.compare(0, strlen(p), p) == 0; };
    int sec;  // step that fills this column
    if (pre("s1_") || name == "t1") sec = ST_4;
    else if (pre("s2_") || name == "t2") sec = ST_51;
    else if (pre("s3_") || name == "t3") sec = ST_52;
    else if (pre("s8_") || name == "t8") sec = ST_62;
    else if (pre("s9_") || name == "t9") sec = ST_7;
    else sec = ST_BF;  // found, d, bits_known, bf_*, tbf
    if (sec == ST_4) return step == ST_4;
    if (sec == ST_51) return step == ST_51;
    return step >= ST_52 && sec <= step;  // 5.2 and later are run up to the chosen step
}

// One key, up to the chosen step (see the top of this file).
static Result run_step(u64 seed, long idx, const Params &P, int step) {
    if (step == ST_FULL) return run_key(seed, idx, P);
    Result res;
    res.idx = idx;
    double T0 = now();
    Rng R(seed);
    Key key = random_weak_key(R);
    Oracle O(key);
    AttackState st;
    const char *fail = nullptr;
    if (step == ST_4) {
        if (!section4(O, R, P, st, res)) fail = "s1";
    } else {
        u16 a[4], b[4], c[4];
        Hint::ss_elements(O, a, b, c);  // Section 4 given (its output when it succeeds)
        set_section4_output(O, a, b, c, st, res);
        if (step == ST_51) {
            if (!section5_1(O, R, P, st, res)) fail = "s2";
        } else {
            Hint::w1_cosets(O, st.w1_coset);  // Section 5.1 given
            if (!section5_2(O, R, P, st, res)) fail = "s3";
            else if (step >= ST_62 && !section6(O, R, P, st, res)) fail = "s8";
            else if (step >= ST_7 && !section7(O, R, P, st, res)) fail = "s9";
            else if (step >= ST_BF && !final_search(O, R, P, st, res)) fail = "bf";
        }
    }
    if (fail) res.fail = fail;
    res.total_q = O.nq;
    res.ttot = now() - T0;
    return res;
}

static u64 key_seed(u64 seed, long idx) {
    u64 s = seed ^ (u64)idx;
    return Rng::splitmix(s);
}

// --step full, 4, 5.1, 5.2, 6.2, 7, bf: one CSV line per key.
static int run_keys(const Options &o, const Params &P, int step, FILE *f) {
    std::vector<std::string> names;
    for (auto &c : csv_fields(Result()))
        if (column_kept(c.first, step)) names.push_back(c.first);
    fprintf(f, "# %s step=%s seed=%llu first=%ld count=%ld ell1=%d ss_log=%d ell2=%d ell3=%d ncoll=%d ell4=%d "
               "bf_log=%d collisions=%s",
            VARIANT_NAME, o.step.c_str(), (unsigned long long)o.seed, o.first, o.count, P.ell1, P.ss_log, P.ell2,
            P.ell3, P.ncoll, P.ell4, P.bf_log, P.coll_search ? "search" : "given");
    if (P.coll_search) fprintf(f, " coll_log=%d", P.coll_log);
    fprintf(f, "\n");
    for (size_t i = 0; i < names.size(); i++) fprintf(f, "%s%s", i ? "," : "", names[i].c_str());
    fprintf(f, "\n");
    fflush(f);
    long nfound = 0, ndone = 0;
    std::map<std::string, long> fails;
    auto one = [&](long idx) {
        Result r = run_step(key_seed(o.seed, idx), idx, P, step);
        std::string line;
        for (auto &c : csv_fields(r))
            if (column_kept(c.first, step)) line += (line.empty() ? "" : ",") + c.second;
#pragma omp critical
        {
            fprintf(f, "%s\n", line.c_str());
            fflush(f);
            ndone++;
            nfound += r.found;
            fails[r.fail.empty() ? "-" : r.fail]++;
        }
    };
    if (P.coll_search) {
        // the collision search is multithreaded: one key at a time
        if (step >= ST_62)
            fprintf(stderr, "collision search: up to 2^%d tweaks per key, table of %.2f GB\n", P.coll_log,
                    CollisionSearch::memory_bytes(P.coll_log) / 1e9);
        for (long idx = o.first; idx < o.first + o.count; idx++) one(idx);
    } else {
#pragma omp parallel for schedule(dynamic, 1)
        for (long idx = o.first; idx < o.first + o.count; idx++) one(idx);
    }
    fprintf(stderr, "%s, step %s, %ld keys:", VARIANT_NAME, o.step.c_str(), ndone);
    if (step == ST_FULL || step == ST_BF) fprintf(stderr, " %ld master keys recovered;", nfound);
    fprintf(stderr, " stopping step:");
    for (auto &kv : fails) fprintf(stderr, " %s=%ld", kv.first.c_str(), kv.second);
    fprintf(stderr, " (\"-\": all the steps run went through)\n");
    return 0;
}

// --step 6.1: the collision search alone, ncoll collisions per key, one key at a time.
static int run_collisions(const Options &o, const Params &P, FILE *f) {
    if (P.ncoll < 1) { fprintf(stderr, "--ncoll must be >= 1\n"); return 1; }
    fprintf(f, "# %s step=6.1 seed=%llu first=%ld count=%ld ell3=%d ncoll=%d coll_log=%d threads=%d\n", VARIANT_NAME,
            (unsigned long long)o.seed, o.first, o.count, P.ell3, P.ncoll, P.coll_log, o.threads);
    fprintf(f, "idx,k,tweaks,log2_tweaks,seconds,in_U,queries\n");
    fflush(f);
    fprintf(stderr, "collision search: up to 2^%d tweaks per key, table of %.2f GB\n", P.coll_log,
            CollisionSearch::memory_bytes(P.coll_log) / 1e9);
    const int NC = P.ncoll;
    std::vector<long> nk(NC, 0);
    std::vector<double> sum_tw(NC, 0), sum_s(NC, 0), min_s(NC, 1e300), max_s(NC, 0);
    long false_pos = 0, short_keys = 0;
    for (long idx = o.first; idx < o.first + o.count; idx++) {
        Rng R(key_seed(o.seed, idx));
        Key key = random_weak_key(R);
        Oracle O(key);
        AttackState st;
        Result res;
        u16 a[4], b[4], c[4];
        Hint::ss_elements(O, a, b, c);  // Section 4 given: the observable G
        set_section4_output(O, a, b, c, st, res);
        std::vector<u64> plains(P.ell3);
        for (auto &x : plains) x = R.next();
        CollisionSearch S(O, st.obs, plains, P.coll_log, o.threads, R.next());
        int k = 0;
        for (; k < NC; k++) {
            Twk v;
            if (!S.next(v)) break;
            int inU = Judge::h1v_in_U(O, v);
            false_pos += !inU;
            double tw = (double)S.found_tweaks[k], sec = S.found_seconds[k];
            fprintf(f, "%ld,%d,%.0f,%.2f,%.1f,%d,%.0f\n", idx, k + 1, tw, log2(tw), sec, inU, tw * P.ell3);
            fflush(f);
            nk[k]++; sum_tw[k] += tw; sum_s[k] += sec;
            min_s[k] = std::min(min_s[k], sec); max_s[k] = std::max(max_s[k], sec);
        }
        if (k < NC) short_keys++;
    }
    fprintf(stderr, "%s, step 6.1, %ld keys, ell3 = %d:\n", VARIANT_NAME, o.count, P.ell3);
    for (int k = 0; k < NC; k++)
        if (nk[k])
            fprintf(stderr, "  %2d collision(s): %ld keys, 2^%.2f tweaks on average (log2 of the mean), %.1f s on average [%.1f, %.1f]\n",
                    k + 1, nk[k], log2(sum_tw[k] / nk[k]), sum_s[k] / nk[k], min_s[k], max_s[k]);
    fprintf(stderr, "  false positives (h1(v) not in U): %ld; keys with fewer than %d collisions within 2^%d tweaks: %ld\n",
            false_pos, NC, P.coll_log, short_keys);
    return 0;
}

int run(const Options &o) {
#ifdef _OPENMP
    if (o.threads > 0) omp_set_num_threads(o.threads);
#endif
    if (o.step == "selftest") return selftest_run();
    if (o.step == "h1dim")
        return h1dim_run(o.seed, o.count, o.nmax, o.threads, o.ss_log >= 0 ? o.ss_log : 8,
                         o.tex.empty() ? nullptr : o.tex.c_str());
    int step = step_of(o.step);
    if (step < 0) { fprintf(stderr, "unknown step: %s\n", o.step.c_str()); return 1; }
    attack_init();
    Params P = params_of(o);
    // CSV lines: to the file given by --out ("-": standard output). By default they are not
    // written, and only the summary is printed (on the standard error).
    const char *path = o.out.empty() ? "/dev/null" : o.out.c_str();
    FILE *f = o.out == "-" ? stdout : fopen(path, "w");
    if (!f) { perror(path); return 1; }
    int ret = step == ST_61 ? run_collisions(o, P, f) : run_keys(o, P, step, f);
    if (f != stdout) fclose(f);
    return ret;
}
