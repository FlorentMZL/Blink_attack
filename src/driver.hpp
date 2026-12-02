// Command-line options shared by main.cpp and the two variants (src/64a, src/64b).
#pragma once
#include <cstdint>
#include <string>

struct Options {
    char variant = 'a';          // 'a': Blink64a (64-bit tweak), 'b': Blink64b (128-bit tweak)
    std::string step = "full";   // full, 4, 5.1, 5.2, 6.1, 6.2, 7, bf, h1dim, selftest
    uint64_t seed = 1;           // key idx is drawn from splitmix(seed ^ idx)
    long first = 0, count = 10;  // keys idx = first .. first + count - 1
    int threads = 0;             // 0: all available threads
    std::string out;             // CSV output file ("-": standard output; default: none)
    // parameters of the attack (Params in attack.hpp)
    int ell1 = 128, ss_log = -1, ell2 = 30, ell3 = 80, ncoll = 3, ell4 = 48, bf_log = 24;
    int w1_maxrounds = 3000;
    bool search = false;         // --collisions search: real birthday search in Section 6.1
    int coll_log = 25;           // at most 2^coll_log tweaks per key for that search
    // --step h1dim
    int nmax = 12;
    std::string tex;
};

namespace blink64a { int run(const Options &o); }
namespace blink64b { int run(const Options &o); }
