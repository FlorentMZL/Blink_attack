// blink_attack: weak-key master-key recovery attack on Blink64a and Blink64b, as a whole
// (Section 8 of the paper) or section by section. See README.md and --help.
#include "driver.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>

static const char *USAGE =
    "Usage: ./blink_attack [--variant a|b] [--step STEP] [options]\n"
    "\n"
    "Steps (default: full):\n"
    "  full      whole attack of Section 8: Sections 4, 5.1, 5.2, 6.2, 7 and the final exhaustive\n"
    "            search, one CSV line per key\n"
    "  4         Section 4 (Schroeppel-Shamir on lists of 2^ss_log elements, helped)\n"
    "  5.1       Section 5.1 (Section 4 given)\n"
    "  5.2       Section 5.2 (Sections 4 and 5.1 given)\n"
    "  6.1       Section 6.1: real tweak-collision search, --ncoll collisions per key, one line per\n"
    "            collision (tweaks, time); one key at a time, on --threads threads\n"
    "  6.2       Sections 5.2 and 6.2 (Sections 4 and 5.1 given)\n"
    "  7         Sections 5.2, 6.2 and 7 (Sections 4 and 5.1 given)\n"
    "  bf        Sections 5.2, 6.2, 7 and the final exhaustive search (Sections 4 and 5.1 given)\n"
    "  h1dim     average-case simulation of Section 6.2 (Figure 3): bits of h1 determined\n"
    "            after n = 0..nmax collisions\n"
    "  selftest  official test vector of the specification, U, Im(h1) + U on 10 000 keys, Section 4,\n"
    "            full attack on 3 keys\n"
    "\n"
    "Keys:\n"
    "  --seed S       key idx is drawn from splitmix(S ^ idx) (default 1)\n"
    "  --first I      first key index (default 0)\n"
    "  --count N      number of keys (default 10)\n"
    "  --threads T    threads (default: all); keys run in parallel, except with the collision search\n"
    "  --out FILE     CSV output file, \"-\" for the standard output (default: none, only the\n"
    "                 summary is printed)\n"
    "\n"
    "Parameters of the attack (defaults of the paper):\n"
    "  --ell1 128     Section 4: number of tweak cubes\n"
    "  --ss_log 13    Section 4: log2 of the size of the (helped) lists L_j (8 for --step h1dim)\n"
    "  --ell2 30      Section 5.2: number of structures per guess\n"
    "  --ell3 80      Section 6: number of plaintexts of the collision search and check (<= 127)\n"
    "  --ncoll 3      Section 6.2: initial number of collisions (more until h1 is determined);\n"
    "                 --step 6.1: number of collisions searched per key\n"
    "  --ell4 48      Section 7: number of pairs per nibble position\n"
    "  --bf_log 24    final search: at most 2^bf_log keys per candidate (help beyond)\n"
    "  --w1_maxrounds 3000   Section 5.1: give up after this many filtering rounds\n"
    "\n"
    "Collisions (Sections 6.2 and later):\n"
    "  --collisions given    (default) each collision is handed over by the hint, as in Section 8\n"
    "  --collisions search   real birthday search of Section 6.1 (about 40 s per key on 14\n"
    "                        threads, and 1.6 GB (64a) / 2.1 GB (64b) of memory for coll_log 25)\n"
    "  --coll_log 25         at most 2^coll_log tweaks per key for the search\n"
    "\n"
    "--step h1dim:\n"
    "  --nmax 12      largest number of collisions\n"
    "  --tex FILE     also write the averages as \\setresult{...}{...} lines\n";

int main(int argc, char **argv) {
    Options o;
    for (int i = 1; i < argc; i++) {
        auto arg = [&](const char *n) { return !strcmp(argv[i], n) && i + 1 < argc; };
        if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) { fputs(USAGE, stdout); return 0; }
        else if (arg("--variant")) {
            const char *v = argv[++i];
            if (!strcmp(v, "a") || !strcmp(v, "64a")) o.variant = 'a';
            else if (!strcmp(v, "b") || !strcmp(v, "64b")) o.variant = 'b';
            else { fprintf(stderr, "--variant must be a or b\n"); return 1; }
        }
        else if (arg("--step")) o.step = argv[++i];
        else if (arg("--seed")) o.seed = strtoull(argv[++i], 0, 0);
        else if (arg("--first")) o.first = atol(argv[++i]);
        else if (arg("--count")) o.count = atol(argv[++i]);
        else if (arg("--threads")) o.threads = atoi(argv[++i]);
        else if (arg("--out")) o.out = argv[++i];
        else if (arg("--ell1")) o.ell1 = atoi(argv[++i]);
        else if (arg("--ss_log")) o.ss_log = atoi(argv[++i]);
        else if (arg("--ell2")) o.ell2 = atoi(argv[++i]);
        else if (arg("--ell3")) o.ell3 = atoi(argv[++i]);
        else if (arg("--ncoll")) o.ncoll = atoi(argv[++i]);
        else if (arg("--ell4")) o.ell4 = atoi(argv[++i]);
        else if (arg("--bf_log")) o.bf_log = atoi(argv[++i]);
        else if (arg("--w1_maxrounds")) o.w1_maxrounds = atoi(argv[++i]);
        else if (arg("--collisions")) {
            const char *c = argv[++i];
            if (!strcmp(c, "search")) o.search = true;
            else if (!strcmp(c, "given")) o.search = false;
            else { fprintf(stderr, "--collisions must be given or search\n"); return 1; }
        }
        else if (arg("--coll_log")) o.coll_log = atoi(argv[++i]);
        else if (arg("--nmax")) o.nmax = atoi(argv[++i]);
        else if (arg("--tex")) o.tex = argv[++i];
        else { fprintf(stderr, "unknown argument: %s (see --help)\n", argv[i]); return 1; }
    }
    if (o.ell1 < 1 || o.ell1 > 128) { fprintf(stderr, "--ell1 must be between 1 and 128\n"); return 1; }
    if (o.ell3 < 1 || o.ell3 > 127) { fprintf(stderr, "--ell3 must be between 1 and 127\n"); return 1; }
    if (o.coll_log < 10 || o.coll_log > 34) { fprintf(stderr, "--coll_log must be between 10 and 34\n"); return 1; }
    return o.variant == 'a' ? blink64a::run(o) : blink64b::run(o);
}
