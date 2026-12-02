# Supplementary material: weak-key master-key recovery on Blink64a and Blink64b

Three programs:
- `blink_attack` runs the attack of the paper on random keys of the weak-key space WK. It can run
  the whole attack (the experiments of Section 8) or each section on its own.
- `ss_blink` runs the Schroeppel-Shamir algorithm of Section 4 on Blink64a without help, on lists
  of `2^R` elements (`R = 28`: the measurement of Appendix B; smaller `R`: the same algorithm with
  `28 - R` key bits per column set to their right value).
- `verify_converse` checks exhaustively the converse of Theorem 2 (equivalent keys of
  Section 4), as described in Appendix A.2.

## Requirements

- A 64-bit C++17 compiler with the GCC builtins (`__builtin_ctzll`, `__builtin_parityll`, ...)
  and `unsigned __int128`: g++ >= 9 or clang. The code uses no x86 intrinsics. Tested with
  g++ 11.4 on x86-64 Linux (Ubuntu 22.04); other compilers and systems were not tested.
- OpenMP, for `ss_blink` and `verify_converse`, and for the multithreading of `blink_attack`.
  `blink_attack` also builds without it (`make blink_attack OMP=`), on a single thread.
- `ss_blink` with `--R 28`: about 40 GiB of memory. On Linux, its hash table uses huge pages;
  on other systems it uses normal pages (slower).
- Python 3 for the scripts; `scripts/exact_p1_p2.py` also needs numpy.

The Makefile adds `-march=native` when the compiler accepts it: rebuild (`make clean && make`)
on each machine, or set the flags yourself, e.g. `make CXXFLAGS="-O3 -std=c++17"`.


## Build

```
make            # builds ./blink_attack, ./ss_blink and ./verify_converse
make test       # self-tests of both variants (official test vectors, U, Im(h1) + U on 10 000 keys,
                #   Section 4, 3 full attacks; a few seconds)
```

## Usage

```
./blink_attack --variant a|b --step STEP [--seed S --first I --count N --threads T --out FILE] [parameters]
./blink_attack --help
```

`--variant a` is Blink64a (64-bit tweak), `--variant b` is Blink64b (128-bit tweak).
Key number `idx` is drawn from `splitmix(seed ^ idx)`, the same for both variants (the runs
of Section 8 use the same 100 000 master keys for Blink64a and Blink64b), so a run can be split into chunks
(`--first`, `--count`) over several machines. Keys run in parallel on `--threads` threads. The
CSV lines are written to the file given by `--out` (`--out -`: standard output), as keys
complete, not in `idx` order; without `--out`, only the summary is printed.

The key sets of different seeds overlap: key `idx` of seed `S` is key `idx ^ S ^ S'` of seed
`S'`. In particular, the 10 000 keys of Figure 3 (seed 12, `idx` < 10 000) are among
the 100 000 keys of Section 8 (seed 1): key `idx` of seed 12 is key `13 ^ idx` of seed 1. The
other experiments with seed 1 (Sections 5.1, 5.2 and 6.1) use the first keys of Section 8.

| `--step`   | What runs | Output |
|------------|-----------|--------|
| `full`     | Whole attack (Section 8): Sections 4, 5.1, 5.2, 6.2, 7, final exhaustive search | one CSV line per key |
| `4`        | Section 4 | CSV, columns `s1_*` |
| `5.1`      | Section 5.1 (Section 4 given) | CSV, columns `s2_*` |
| `5.2`      | Section 5.2 (Sections 4 and 5.1 given) | CSV, columns `s3_*` |
| `6.1`      | Real tweak-collision search (Section 4 given), `--ncoll` collisions per key | one line per collision |
| `6.2`      | Sections 5.2 and 6.2 (Sections 4 and 5.1 given) | CSV, `s3_*`, `s8_*` |
| `7`        | Sections 5.2, 6.2 and 7 (Sections 4 and 5.1 given) | CSV, `s3_*`, `s8_*`, `s9_*` |
| `bf`       | Sections 5.2, 6.2, 7 and the final exhaustive search (Sections 4 and 5.1 given) | CSV |
| `h1dim`    | Average-case simulation of Section 6.2 (Figure 3) | averages, and `\setresult` lines with `--tex` |
| `selftest` | Self-tests | text |

"Given" means that the output of that section is computed from the key instead of being
recomputed. This is only done for the two sections whose output is a single value:
- Section 4 gives the classes of `(rk4, rk5, w2)` and the observable G. When Section 4 succeeds,
  which it did for all the keys of our runs, this is exactly what it returns.
- Section 5.1 gives the cosets `Col_j(w1) + V_4`.

Sections 5.2, 6.2 and 7 always run, because their outputs are lists of candidates that the
next sections use.

Parameters (defaults are those of the paper): `--ell1 128`, `--ss_log 13`, `--ell2 30`,
`--ell3 80`, `--ncoll 3`, `--ell4 48`, `--bf_log 24`. With `--collisions search`,
Sections 6.2 and later use the real collision search instead of the hint (see below), and keys
then run one at a time.

## What the program is helped with

The attack only talks to the cipher through an encryption oracle that counts its queries. The
only information derived from the key, all in `class Hint` of `src/64?/attack.cpp`:

1. **Section 4.** Schroeppel–Shamir runs on random sub-lists of `2^ss_log` elements of the lists
   `L_j` (instead of `2^29.28`), each containing the right element. The 4-list algorithm itself
   runs in full.
2. **Section 6.** By default (`--collisions given`), each collision is a difference `v` drawn
   uniformly in `{v : h1(v) in U}`. It is then checked with the oracle on the `ell3` plaintexts.
   With `--collisions search` there is no help here: the collisions come from the birthday
   search of Section 6.1, run on the same `ell3` plaintexts.
3. **Final exhaustive search.** If more than `2^bf_log` keys remain, `d - bf_log` free
   coordinates are set to their right value.
4. **Skipped sections** of `--step` other than `full` and `4` (see above).

`class Judge` compares the outputs of each step with the key. It only feeds the `*_ok`
statistics, and the attack never reads them.

## Reproducing the results of the paper

All the commands below are run from this directory. `scripts/summary.py` prints the quantities
of the paper from an output file (plain or `.gz`).

**Section 8: Table 2, "Success", "Cost", and "Recovering the last master key bits"**
(100 000 keys per variant; about 4.4 s per key and per thread on an AMD EPYC 9754):

```
./blink_attack --variant a --step full --seed 1 --first 0 --count 100000 --threads 128 --out res64a.csv
./blink_attack --variant b --step full --seed 1 --first 0 --count 100000 --threads 128 --out res64b.csv
python3 scripts/summary.py res64a.csv
python3 scripts/summary.py res64b.csv
```

The output files of these two runs are in `results/`. To get the numbers of the paper without
running the attack:

```
python3 scripts/summary.py results/res64a.csv.gz
python3 scripts/summary.py results/res64b.csv.gz
```

These files were written by an earlier build of `blink_attack`, which differs from the current
one only in details that do not change the candidates kept by the attack: it did not output the
columns `s2_fst`, `s2_snd` and `s8_tw` yet (`summary.py` skips them), its `s3_q` counts the 16
values of the c-step of Section 5.2 instead of 8 (41 461 structures on average instead of
41 265), and a new run with the same seed may give slightly different counts in the columns of
Section 6.2 (`s8_*`), since the collisions are drawn from the random generator in a different
order. The other columns are the same as in a new run with the same seed (times excepted).

**Section 6.2: Figure 3 and the bits of h1 recovered** (10 000 keys per variant, which
are among the keys of Section 8, see "Usage"; the averages per number of collisions n are
printed, `det` being the curve of the figure):

```
./blink_attack --variant a --step h1dim --seed 12 --count 10000 --nmax 12 --tex h1_dimension_avg.tex
./blink_attack --variant b --step h1dim --seed 12 --count 10000 --nmax 12 --tex h1_dimension_avg_64b.tex
```

**Section 6.1: running time of the collision search** (one key at a time; table of 1.6 GB for
Blink64a and 2.1 GB for Blink64b with `--coll_log 25`):

```
./blink_attack --variant a --step 6.1 --seed 1 --count 10 --ncoll 5 --threads 14
./blink_attack --variant b --step 6.1 --seed 1 --count 10 --ncoll 5 --threads 14
```

The averages per number of collisions are printed at the end. On 14 threads of an Intel Core
Ultra 7 165U, three collisions took 44 s per key on average for Blink64a and 49 s for Blink64b
(numbers of the paper).

**Sections 5.1 and 5.2: running times** (one thread, numbers of the paper):

```
./blink_attack --variant a --step 5.1 --seed 1 --count 1000 --threads 1 --out s51.csv
./blink_attack --variant a --step 5.2 --seed 1 --count 1000 --threads 1 --out s52.csv
python3 scripts/summary.py s51.csv
python3 scripts/summary.py s52.csv
```

The time of Section 5.1 is the column `t2` (four columns); the time and the number of structures
of Section 5.2 are `t3` and `s3_q / 16`. Numbers of structures of the two steps of Section 5.1 on
column 0 (521.84 and 37.36 in the paper; about 4 minutes on 14 threads):

```
./blink_attack --variant a --step 5.1 --seed 1 --count 120000 --threads 14 --out s51_120k.csv
python3 scripts/summary.py s51_120k.csv
```

**Appendix B: running time of Schroeppel-Shamir on the full lists** (Blink64a, `rk4 + rc4'`
restricted to `(0x1 + <0x2, 0x5, 0xf>)^16`, lists of `2^28` elements, about 40 GiB of memory).
The measurement of the paper processes the value of sigma of the right key, then 10 others:

```
./ss_blink --R 28 --seed 1 --count 10
```

The program prints the time to build and sort the four lists, the time per value of sigma and
its extrapolation to the `2^28` values, and checks that the right `w2`, `rk5` and cosets of `rk4`
are found. With a smaller `R`, the whole enumeration runs on a laptop and finds the right key
alone (`--truth 0`: the values of sigma are processed in order, without starting with the right
one); the time per value of sigma grows as `2^R`:

```
./ss_blink --R 16 --seed 1 --truth 0
```

**Section 5.1: Proposition 4, Appendix E and Remark 1**
(exact values, a few minutes; requires numpy):

```
python3 scripts/exact_p1_p2.py
```

The script derives the expression of the state for each wrong coset by following the cipher,
checks it against Lemma 9 for the coset `(0xf, 0, 0) + C_1`, recomputes
Lemma 11 from the formulas of `X`, `Y` and `Z` (`rho_X` and `rho_Y` for
each of the 256 values of `beta`, the conditional expectations of `rho_Z`, `651/2048` and
`p_1 = 2699/4096`), the values of Remark 1, and all the values of the
proposition: `p_1` on the 256 cosets `(da, db, 0) + C_1` and `p_2` on the 16 cosets
`(dc, 0, 0) + C_2`, and the data complexity of Section 5.1 (Proposition 12:
`520.96` and `36.5` structures, and `521.75` key by key). Each statement is printed with `[ok]` or `[FAILED]`.

**Appendix of Section 5.2: Proposition 13, Lemma 14 and the remark on
the 2560 values** (exhaustive, 15 s, no dependency):

```
python3 scripts/integral_psi.py
```

**Appendix A.2: converse of Theorem 2** (1 min 15 s on 14 threads of an Intel Core Ultra 7 165U, 0.9 GB of memory; Blink64a and Blink64b have the same S-box, MixColumns and constants `rc5`, `rc5'`,
so one run covers both):

```
./verify_converse
```

For each column `j`, the program computes the Walsh spectra of the `2^16` functions
`G_{j,a_j,b_j,0}` and checks that (1) two functions with distinct `a_j` never have the same
absolute Walsh spectrum, and (2) for a fixed `a_j`, the relations
`G_{j,a_j,b'_j,0} = G_{j,a_j,b_j,0} o Add_omega + eps` are exactly those given by conditions 2
and 3 of the theorem: the classes of keys are the cosets predicted by `A`, and the `omega` are
exactly `Col_j(B)`. Every relation found is also checked on the truth tables. The last line is
`Converse of Theorem 2: VERIFIED for the 4 columns` (exit code 0) or `FAILED`.

**Whole attack with the real collision search** (no help in Section 6):

```
./blink_attack --variant a --step full --collisions search --seed 1 --count 10 --threads 14
```

**Quick checks** (a few seconds to a few minutes):

```
./blink_attack --variant a --step full --count 20
./blink_attack --variant b --step 7 --count 200
./blink_attack --variant a --step 5.2 --count 200 --ell2 30
```

## Output columns (`--step full`, and the subsets written by the other steps)

| Column | Meaning |
|--------|---------|
| `idx` | key number |
| `fail` | `-` if all the steps run went through, otherwise the step where the attack stopped: `s1` (Section 4), `s2` (5.1), `s3` (5.2), `s8` (6; also when more than 12 directions of h1 are left after the collisions, too many to enumerate: see `s8_free`), `s9` (7), `bf` (final search) |
| `found` | 1 iff the recovered master key is the right one |
| `*_ok` | verdict of the Judge: 1 = the right value is among the outputs of the step (statistics only) |
| `s1_sol` | number of Schroeppel–Shamir solutions (exactly 1 is needed) |
| `s1_bits` | key bits known after Section 4; the class found has `2^(160 - s1_bits)` elements |
| `s1_listlog` | log2 of the size of the full lists `L_j` |
| `s2_q`, `s3_q` | queries of Sections 5.1 and 5.2 |
| `s2_fst`, `s2_snd` | structures used on column 0 by the first and the second step of Section 5.1 (Algorithms 2 and 3) |
| `s3_n0..n3` | candidates for `(Col_j(w1), Col_j(rk1))` per column; `s3_logc` = log2 of their product |
| `s8_coll` | collisions used (`ncoll`, more until h1 is determined) |
| `s8_rej` | collisions rejected by the check on `ell3` plaintexts |
| `s8_free` | dimension of the set of h1 still possible (0 = determined; Blink64b: not counting `s8_inv`) |
| `s8_inv` | (Blink64b) directions of h1 that no collision determines (1: the bit `y_189`), left to the final search |
| `s8_cand` | candidates for `(w1, rk1, h1)` after Section 6.2 |
| `s8_q` | queries of Section 6 (collision checks; plus the search with `--collisions search`) |
| `s9_surv` | candidates surviving Section 7 (Algorithm 5); `s9_q` its queries |
| `d` | dimension of the affine space of master keys left for the final search; `bits_known` = 448 − `d` |
| `bf_n`, `bf_help`, `bf_tested` | candidates enumerated, coordinates set by the hint, keys tested |
| `total_q` | total number of queries (the collision search included only with `--collisions search`) |
| `t1 t2 t3 t8 t9 tbf ttot` | time in seconds of each step and in total |
| `s8_tw` | tweaks drawn by the collision search (0 when the collisions are given) |

`--step 6.1` writes `idx,k,tweaks,log2_tweaks,seconds,in_U,queries`: for the k-th collision of
key `idx`, the number of tweaks drawn and the time when it was found, whether `h1(v)` is in U
(0 = false positive), and the queries (`ell3` per tweak).

## Files

```
Makefile, README.md
src/main.cpp                 command line, dispatch to the variant
src/driver.hpp               options shared by main.cpp and the variants
src/common/steps.inc         --step modes (included in each variant)
src/common/collision_search.inc   birthday search of Section 6.1 (included in each variant)
src/64a/, src/64b/           one variant each, in namespace blink64a / blink64b:
    blink.hpp, blink.cpp     the cipher
    attack.hpp, attack.cpp   the attack, section by section
    h1dim.inc                --step h1dim
    tests.inc                --step selftest
    variant.cpp              translation unit of the variant
src/ss/ss_blink.cpp          ss_blink (uses the cipher of src/64a)
src/eqkeys/verify_converse.cpp   verify_converse (uses the constants of src/64a)
scripts/summary.py           summary of an output file
scripts/exact_p1_p2.py       exact values of Proposition 4
scripts/integral_psi.py      exhaustive checks of Proposition 13
results/res64a.csv.gz        output of the Section 8 run on Blink64a (100 000 keys, seed 1)
results/res64b.csv.gz        output of the Section 8 run on Blink64b (100 000 keys, seed 1)
```
