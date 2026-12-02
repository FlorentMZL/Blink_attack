// =====================================================================================
// Section 6.1: tweak collisions by a birthday search (--collisions search, --step 6.1)
// =====================================================================================
// Included by 64a/attack.cpp and 64b/attack.cpp inside their namespace, after the definition
// of Oracle, Obs, Rng, now() and of the variant's tweak type Twk and draw_tweak(Rng &).
//
// The ell3 plaintexts m_1, ..., m_ell3 are fixed. For random tweaks t, the signature
// (G(E~(m_i, t)))_{1 <= i <= ell3}, computed with the observable of Section 4, is stored in a
// hash table indexed by the signature; two tweaks t, t' with the same signature give the
// collision v = t + t' (h1(v) in U, except for a false positive). The table is kept between
// calls, so that the further collisions needed when h1 is not yet determined come from the same
// search and the same plaintexts, as in the paper.
//
// Multithreaded (OpenMP): the table is split into NSH shards, each protected by its own lock.
// The queries are counted (ell3 per tweak) and added to the oracle's counter. The order in which
// the threads find the collisions is not reproducible from one run to the next.
class CollisionSearch {
public:
    // At most 2^log_max tweaks in total; threads <= 0: all available threads.
    CollisionSearch(Oracle &O, const Obs &obs, const std::vector<u64> &plains, int log_max, int threads,
                    u64 seed)
        : O_(O), obs_(obs), plains_(plains), threads_(threads), seed_(seed), budget_(1ULL << log_max),
          locks_(NSH) {
        u64 per = 1;
        while (per < (budget_ / NSH) * 3 / 2 + 16) per <<= 1;
        per_shard_ = per;
        table_.assign((size_t)NSH * per, Entry());
    }
    // Next collision with a new v != 0; false if the 2^log_max tweaks are exhausted.
    bool next(Twk &v) {
        if (found_.size() <= given_) search();
        if (found_.size() <= given_) return false;
        v = found_[given_++];
        return true;
    }
    u64 tweaks() const { return std::min<u64>(ntw_.load(), budget_); }  // tweaks drawn so far
    double seconds() const { return secs_; }                            // search time so far
    // For each collision found (in the order of discovery): tweaks drawn and time at that moment.
    std::vector<u64> found_tweaks;
    std::vector<double> found_seconds;
    static size_t memory_bytes(int log_max) {
        u64 b = 1ULL << log_max, per = 1;
        while (per < (b / NSH) * 3 / 2 + 16) per <<= 1;
        return (size_t)NSH * per * sizeof(Entry);
    }

private:
    struct Entry { u64 lo = 0, hi = 0; Twk t = 0; };  // signature (bit 63 of hi: slot used), tweak
    static const int NSH = 65536;
    static const u64 USED = 1ULL << 63;
    Oracle &O_;
    const Obs &obs_;
    const std::vector<u64> &plains_;
    int threads_;
    u64 seed_, budget_, per_shard_ = 0;
    std::vector<Entry> table_;
    std::vector<std::mutex> locks_;
    std::mutex res_lock_;
    std::atomic<u64> ntw_{0};
    std::vector<Twk> found_;
    size_t given_ = 0;
    int rounds_ = 0;
    double secs_ = 0;

    static u64 mix(u64 z) {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    // Inserts (signature, t); returns true and the other tweak if the signature was already there.
    bool insert(u64 lo, u64 hi, Twk t, Twk &other) {
        u64 h = mix(lo ^ mix(hi));
        size_t sh = (size_t)(h % NSH);
        Entry *T = &table_[sh * per_shard_];
        u64 mask = per_shard_ - 1;
        std::lock_guard<std::mutex> g(locks_[sh]);
        for (u64 i = (h / NSH) & mask;; i = (i + 1) & mask) {
            Entry &e = T[i];
            if (!(e.hi & USED)) { e.lo = lo; e.hi = hi; e.t = t; return false; }
            if (e.lo == lo && e.hi == hi) { other = e.t; return true; }
        }
    }
    void search() {
        const size_t target = given_ + 1;
        const int L = (int)plains_.size();  // ell3 <= 127 (checked in main)
        std::atomic<bool> done{false};
        double t0 = now(), base = secs_;
        int round = rounds_++;
        int nth = threads_;
#ifdef _OPENMP
        if (nth <= 0) nth = omp_get_max_threads();
#else
        nth = 1;
#endif
#pragma omp parallel num_threads(nth)
        {
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            u64 sd = seed_ ^ ((u64)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((u64)round << 48);
            Rng R(Rng::splitmix(sd));
            long q = 0;
            while (!done.load(std::memory_order_relaxed)) {
                if (ntw_.fetch_add(1) >= budget_) break;
                Twk t = draw_tweak(R);
                u64 lo = 0, hi = 0;
                for (int i = 0; i < L; i++) {
                    u64 b = (u64)obs_(O_.enc_uncounted(plains_[i], t));
                    if (i < 64) lo |= b << i; else hi |= b << (i - 64);
                }
                q += L;
                Twk other;
                if (insert(lo, hi | USED, t, other) && other != t) {
                    Twk v = t ^ other;
                    std::lock_guard<std::mutex> g(res_lock_);
                    if (std::find(found_.begin(), found_.end(), v) == found_.end()) {
                        found_.push_back(v);
                        found_tweaks.push_back(std::min<u64>(ntw_.load(), budget_));
                        found_seconds.push_back(base + now() - t0);
                        if (found_.size() >= target) done = true;
                    }
                }
            }
#pragma omp atomic
            O_.nq += q;
        }
        secs_ = base + now() - t0;
    }
};
