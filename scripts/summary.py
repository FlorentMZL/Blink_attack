"""Summary of an output file of blink_attack (plain or .gz).

    python3 scripts/summary.py res64a.csv

For --step full (or bf, 7, 6.2, ...): the quantities of Table 2 and of the paragraphs
"Success" and "Cost" of Section 8, and of the section "Recovering the last master key bits",
for the columns present in the file. For --step 6.1: tweaks and time per number of collisions.
"""
import csv
import gzip
import math
import sys
from collections import Counter


def rows_of(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        lines = [l for l in f if not l.startswith("#")]
    return list(csv.DictReader(lines))


def stats(vals):
    return min(vals), max(vals), sum(vals) / len(vals)


def summary_keys(R):
    cols = R[0].keys()
    n = len(R)
    print(f"keys: {n}")
    print("stopping step:", dict(Counter(r["fail"] for r in R)), '("-": all the steps run went through)')
    if "found" in cols:
        print(f"master key recovered: {sum(int(r['found']) for r in R)} / {n}")
    if "s1_bits" in cols:
        lo, hi, m = stats([160 - float(r["s1_bits"]) for r in R])
        print(f"Section 4: candidates for (rk4, rk5, w2) 2^{lo:.0f} to 2^{hi:.0f} (mean of log2 {m:.2f}); "
              f"s1_sol = 1 on {sum(r['s1_sol'] == '1' for r in R)}, s1_ok = 1 on {sum(r['s1_ok'] == '1' for r in R)}")
        print(f"           bits known after Section 4 (s1_bits): mean {sum(float(r['s1_bits']) for r in R) / n:.3f}")
    if "s2_ok" in cols:
        print(f"Section 5.1: s2_ok = 1 on {sum(r['s2_ok'] == '1' for r in R)}")
        if "s2_fst" in cols:
            ok = [r for r in R if r["fail"] != "s2"]
            for c, name in (("s2_fst", "first step (Algorithm 2)"), ("s2_snd", "second step (Algorithm 3)")):
                v = [int(r[c]) for r in ok]
                m = sum(v) / len(v)
                sd = math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1)) if len(v) > 1 else 0
                print(f"             {name}, column 0: {m:.2f} structures on average over {len(v)} runs "
                      f"(standard error {sd / math.sqrt(len(v)):.2f})")
        q = [int(r["s2_q"]) for r in R]
        print(f"             queries (4 columns): 2^{math.log2(sum(q) / n):.2f} on average")
    if "s3_logc" in cols:
        lo, hi, m = stats([float(r["s3_logc"]) for r in R])
        print(f"Sections 5.1-5.2: candidates for (w1, rk1) 2^{lo:.0f} to 2^{hi:.0f} (mean of log2 {m:.3f}); "
              f"s3_ok = 1 on {sum(r['s3_ok'] == '1' for r in R)}")
        st = [int(r["s3_q"]) / 16 for r in R]
        print(f"Section 5.2: {sum(st) / n:.0f} structures on average (s3_q / 16) = 2^{math.log2(sum(st) / n):.2f}")
    if "s8_cand" in cols:
        print("Section 6.2: candidates for (w1, rk1, h1):", dict(sorted(Counter(int(r["s8_cand"]) for r in R).items())),
              f"; s8_ok = 1 on {sum(r['s8_ok'] == '1' for r in R)}")
        c = Counter(int(r["s8_coll"]) for r in R)
        print(f"             collisions: 3 on {c[3]} keys ({100 * c[3] / n:.1f}%), at most {max(c)}; "
              f"distribution {dict(sorted(c.items()))}")
        if "s8_inv" in cols:
            print("             invisible directions (s8_inv):", dict(Counter(r["s8_inv"] for r in R)))
        tw = [int(r["s8_tw"]) for r in R if "s8_tw" in r and r["s8_tw"] not in ("", "0")]
        if tw:
            print(f"             collision search: 2^{math.log2(sum(tw) / len(tw)):.2f} tweaks per key (log2 of the mean)")
    if "s9_surv" in cols:
        print("Section 7: surviving candidates:", dict(Counter(r["s9_surv"] for r in R)),
              f"; s9_ok = 1 (right candidate alone, rk2 determined) on {sum(r['s9_ok'] == '1' for r in R)}")
        q = [int(r["s9_q"]) for r in R]
        print(f"           queries 2^{math.log2(sum(q) / n):.2f} on average (2^{math.log2(min(q)):.2f} to 2^{math.log2(max(q)):.2f})")
    if "d" in cols:
        D = [int(r["d"]) for r in R if int(r["d"]) >= 0]
        if D:
            lo, hi, m = stats(D)
            print(f"final search: bits left d {lo} to {hi} (mean {m:.3f}); bits known 448 - d {448 - hi} to {448 - lo} "
                  f"(mean {448 - m:.3f})")
    q = [int(r["total_q"]) for r in R]
    print(f"queries per key: 2^{math.log2(sum(q) / n):.2f} on average (2^{math.log2(min(q)):.2f} to 2^{math.log2(max(q)):.2f})")
    for t, name in (("t1", "Section 4"), ("t2", "Section 5.1"), ("t3", "Section 5.2"), ("t8", "Section 6"),
                    ("t9", "Section 7"), ("tbf", "final search"), ("ttot", "total")):
        if t in cols:
            v = [float(r[t]) for r in R]
            print(f"time {name}: {sum(v) / n:.3f} s per key on average, {sum(v):.0f} s in total")


def summary_collisions(R):
    by_k = {}
    for r in R:
        by_k.setdefault(int(r["k"]), []).append(r)
    print(f"keys: {len(set(r['idx'] for r in R))}")
    for k in sorted(by_k):
        L = by_k[k]
        tw = [float(r["tweaks"]) for r in L]
        s = [float(r["seconds"]) for r in L]
        print(f"{k:2d} collision(s): {len(L)} keys, 2^{math.log2(sum(tw) / len(tw)):.2f} tweaks (log2 of the mean), "
              f"{sum(s) / len(s):.1f} s on average [{min(s):.1f}, {max(s):.1f}]")
    print(f"false positives (h1(v) not in U): {sum(r['in_U'] == '0' for r in R)}")


if __name__ == "__main__":
    R = rows_of(sys.argv[1])
    if not R:
        sys.exit("no data line")
    (summary_collisions if "in_U" in R[0] else summary_keys)(R)
