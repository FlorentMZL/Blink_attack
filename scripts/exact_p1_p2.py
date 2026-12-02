#!/usr/bin/env python3
"""Exact values of Proposition 4 (Section 5.1), of the lemmas of Appendix E
and of Remark 1.

    python3 scripts/exact_p1_p2.py [--col C]

p_1(a, b) is the probability that the test (E^{a,b,0}_{theta,t}) of Section 5.1 holds, p_2(c)
that (E^^{c,w1[4],w1[8]}_{theta,t}) holds, on average over theta, the tweak and the weak key.
All the values are exact (fractions); the only assumption is the one of Appendix E:
h_1(t) is uniform and independent of w1, rk1 and rk2, so that the constants c_j are uniform and
independent.

The script checks, for column C (default 0, the column of the paper):

  1. the constants used in the paper: the classes of the functions p_j (Eq. (2)), the
     nibbles of hat(rc3) + hat(rc3'), and the cosets of beta_0 and beta_8 + beta_12;
  2. Lemma 9, by deriving automatically the expression of m~ for the coset
     (0xf, 0, 0) + C_1 (see "Derivation" below) and comparing it with the matrix of the lemma,
     and Lemma 10 (T_j = 0 for j in {0,5,6,8,9,10,11,13,15});
  3. Lemma 11, from the formulas of X, Y and Z as written in the
     paper: rho_X(beta) = rho_Y(beta) = 1 or 5/8 for EACH beta of the set B (256 elements),
     E[rho_Z | wt(beta_0) even] = 9/16 and E[rho_Z | odd] = 3/16, hence 651/2048 and
     p_1 = 2699/4096;
  4. Remark 1: for a fixed weak key (beta_0 and beta_8 + beta_12 fixed), the
     probability is 25/32 on average if wt(beta_0) is even and 1099/2048 if odd, and ranges
     from 0.53 to 0.81;
  5. Proposition 4, with the automatic derivation: p_1 on the 256 cosets
     (da, db, 0) + C_1 and p_2 on the 16 cosets (dc, 0, 0) + C_2;
  6. the data complexity of Section 5.1: Proposition 12 applied to these
     probabilities (520.96 and 36.5 structures, 2^13.12), and key by key (521.75).

Derivation (used in 2 and 5). After the whitening, column C of the structure is
(kappa, y+da, y+db, y) for the first step and (y+dc, y, y, kappa) for the second one, with y
running over F_2^4 and kappa = theta + w1 uniform. Through the S-box layer and MixColumns, row
r of the column becomes h_r(y) + beta_r, where h_r is the sum of S(y + d) over the other rows
r' != r that depend on y, and beta_r = rk1 + rc1 on this nibble, plus S(kappa) if r is not the
row of kappa. Row r is a "chain" if h_r is not constant. After P and the S-box layer of round 2,
the chain is S(beta_r + h_r(y)); MixColumns copies it to the three other rows of its column, each
of which receives a nibble alpha_i of rk2 + rc2 (plus terms that only depend on theta, w1, rk1):
the alpha_i are distinct nibbles of rk2, hence uniform and independent. After P and the S-box
layer of round 3, position q carries S(alpha_i + S(beta_r + h_r(y))). MixColumns of round 3,
Add_{h_1(t)} and P give nibble j of m~ as the sum of these values over the positions q of the
column of PBOX[j], q != PBOX[j], plus a constant c_j. Then T_j = sum_y p_j(m~_j(y)) only depends
on the parity vector of the multiset {m~_j(y) + c_j}, and the expectation over the alpha and the
c_j factors over the columns of the MixColumns of round 3, as in Lemma 11 of
Appendix E. The beta_r are uniform: beta_r = rk1 + rc1 on a coset of K for the row of
kappa, beta_r uniform for the first other chain (S(kappa) is uniform), and the differences
between the beta_r of the other chains uniform on cosets of K.

Requires numpy. Runs in a few minutes.
"""
import itertools
import math
import sys
import time
from fractions import Fraction

import numpy as np

R = range(16)
# Blink64a and Blink64b (same as src/64a/blink.cpp): S-box, P (new nibble i = old nibble
# PBOX[i]) and round constants rc_1, rc'_1, rc_3, rc'_3 (byte 0 = least significant).
S = [0x1, 0x0, 0x9, 0x3, 0x8, 0x5, 0xe, 0x7, 0x4, 0x2, 0xc, 0xb, 0xa, 0xf, 0x6, 0xd]
PBOX = [0, 5, 11, 10, 1, 6, 4, 13, 2, 12, 9, 15, 3, 7, 14, 8]
PINV = [PBOX.index(o) for o in R]            # old nibble o moves to position PINV[o]
RC1 = [0x44, 0x73, 0x70, 0x03, 0x2e, 0x8a, 0x19, 0x13]
RCP1 = [0x58, 0xb6, 0x8e, 0x72, 0x8f, 0x74, 0x95, 0x0d]
RC3 = [0x6c, 0x0c, 0xe9, 0x34, 0xcf, 0x66, 0x54, 0xbe]
RCP3 = [0xf0, 0x85, 0x60, 0x28, 0x23, 0xb0, 0xd1, 0xc5]
K = [0x0, 0x7, 0x8, 0xf]                     # K = <0x7, 0xf> = LS(g)


def nibbles(byts):
    return [(byts[n // 2] >> (4 * (n % 2))) & 15 for n in R]


def mix(nib):                                # MixColumns: row r = nibbles 4r..4r+3
    tot = [nib[c] ^ nib[4 + c] ^ nib[8 + c] ^ nib[12 + c] for c in range(4)]
    return [tot[c] ^ nib[4 * r + c] for r in range(4) for c in range(4)]  # sum of the 3 others


def mod_k(x):                                # representative of x + K in {0, 1, 2, 3}
    return min(x ^ k for k in K)


wt = lambda v: bin(v).count("1")
g = [wt(0x5 & S[y]) & 1 for y in R]          # g(x) = 0x5 . S(x)
COEFF = mix([a ^ b for a, b in zip(nibbles(RC3), nibbles(RCP3))])    # hat(rc3) + hat(rc3')
DRC1 = [a ^ b for a, b in zip(nibbles(RC1), nibbles(RCP1))]          # rc1 + rc1'
# p_j(z) = g(c_j + S(z)) = g(alpha_j + S(z)), alpha_j = representative of c_j modulo K = LS(g)
PJ = [tuple(g[COEFF[j] ^ S[z]] for z in R) for j in R]

POW = np.array([1 << v for v in R], dtype=np.int64)
POPCNT = np.zeros(1 << 16, dtype=np.int64)
for _b in R:
    POPCNT[(np.arange(1 << 16) >> _b) & 1 == 1] += 1
_PHI = {}


def phi(F):
    """PHI[P] = sum over c of (-1)^{<P, F(. + c)>}: 16 x E_c[(-1)^T] when T only depends on the
    parity vector P (bit v = parity of the number of y with m~_j(y) + c = v)."""
    if F not in _PHI:
        P = np.arange(1 << 16, dtype=np.int64)
        out = np.zeros(1 << 16, dtype=np.int64)
        for c in R:
            mask = sum(1 << v for v in R if F[v ^ c])
            out += 1 - 2 * (POPCNT[P & mask] & 1)
        _PHI[F] = out
    return _PHI[F]


def parity_vector(vals):                     # vals: (..., 16) array of nibbles
    return np.bitwise_xor.reduce(POW[vals], axis=-1)


FAILED = []


def check(ok, what):
    print(f"  [{'ok' if ok else 'FAILED'}] {what}")
    if not ok:
        FAILED.append(what)


# =============================================================================================
# Automatic derivation
# =============================================================================================

class Coset:
    """offsets[r] = d_r for the rows y + d_r of column col, None for the row of kappa."""

    def __init__(self, offsets, col):
        self.col, self.krow = col, offsets.index(None)
        self.H = {}
        for r in range(4):
            h = [0] * 16
            for r2 in range(4):
                if r2 != r and offsets[r2] is not None:
                    h = [h[y] ^ S[y ^ offsets[r2]] for y in R]
            self.H[r] = h
        self.chains = [r for r in range(4) if len(set(self.H[r])) > 1]
        # carriers[q] = (chain row r, index i of the nibble alpha_i of rk2) after round 2
        self.carriers = {}
        for r in self.chains:
            prow, pcol = divmod(PINV[4 * r + col], 4)
            for r2 in range(4):
                if r2 != prow:
                    q = PINV[4 * r2 + pcol]
                    assert q not in self.carriers, "two chains on the same position"
                    self.carriers[q] = (r, 4 * r2 + pcol)
        # blocks = columns of MixColumns of round 3: (carrier positions, [(j, positions used)])
        self.blocks = []
        for c3 in range(4):
            members = [4 * r + c3 for r in range(4)]
            qs = [q for q in members if q in self.carriers]
            specs = [(PINV[n], [q for q in qs if q != n]) for n in members]
            self.blocks.append((qs, specs))

    def expression(self):
        """Nibble j of m~ -> set of (alpha index, beta index) of its terms."""
        out = {}
        for qs, specs in self.blocks:
            for j, used in specs:
                out[j] = {(self.carriers[q][1], 4 * self.carriers[q][0] + self.col) for q in used}
        return out

    def betas(self):
        """All the values of (beta_r) for the chains, each with the same probability."""
        out = []
        others = [r for r in self.chains if r != self.krow]
        b_k = [DRC1[4 * self.krow + self.col] ^ k for k in K] if self.krow in self.chains else [None]
        for bk in b_k:
            if not others:
                out.append({self.krow: bk})
                continue
            head = others[0]
            diffs = [[DRC1[4 * head + self.col] ^ DRC1[4 * r + self.col] ^ k for k in K] for r in others[1:]]
            for s in R:
                acc = [{head: s}]
                for r, ds in zip(others[1:], diffs):
                    acc = [{**a, r: s ^ d} for a in acc for d in ds]
                for a in acc:
                    if bk is not None:
                        a[self.krow] = bk
                    out.append(a)
        return out

    def _values(self, qs, beta):
        """For each carrier q of the block, array over (alpha of each carrier, y)."""
        k, V = len(qs), []
        for t, q in enumerate(qs):
            r = self.carriers[q][0]
            inner = [S[beta[r] ^ self.H[r][y]] for y in R]
            tab = np.array([[S[a ^ v] for v in inner] for a in R], dtype=np.int64)
            shape = [1] * k + [16]
            shape[t] = 16
            V.append(tab.reshape(shape))
        return V

    def block_factor(self, qs, specs, beta):
        """E over the alpha and the c_j of the block of prod_j (-1)^{T_j}."""
        if not qs:
            return Fraction(1)
        V, k = self._values(qs, beta), len(qs)
        acc = np.ones((16,) * k, dtype=np.int64)
        for j, used in specs:
            arr = np.zeros((16,) * k + (16,), dtype=np.int64)
            for q in used:
                arr = arr ^ V[qs.index(q)]
            acc = acc * phi(PJ[j])[parity_vector(arr)]
        return Fraction(int(acc.sum()), 16 ** k * 16 ** len(specs))

    def always_zero(self, j):
        """True iff T_j = 0 for every beta, alpha and c_j."""
        for qs, specs in self.blocks:
            for jj, used in specs:
                if jj != j:
                    continue
                for beta in self.betas():
                    V = self._values(qs, beta)
                    arr = np.zeros((16,) * len(qs) + (16,), dtype=np.int64)
                    for q in used:
                        arr = arr ^ V[qs.index(q)]
                    if not (phi(PJ[j])[parity_vector(arr)] == 16).all():
                        return False
                return True
        return False

    def _probability(self, bets):
        if not hasattr(self, "_cache"):
            self._cache = {}
        total = Fraction(0)
        for beta in bets:
            prod = Fraction(1)
            for qs, specs in self.blocks:
                key = (tuple(qs), tuple(beta[self.carriers[q][0]] for q in qs))
                if key not in self._cache:
                    self._cache[key] = self.block_factor(qs, specs, beta)
                prod *= self._cache[key]
            total += prod
        return (1 + total / len(bets)) / 2

    def probability(self):
        """Average over the weak keys."""
        return self._probability(self.betas())

    def probability_fixed_key(self, k0):
        """For a fixed weak key: k0[r] = rk1 + rc1 on nibble 4r + col, S(kappa) uniform."""
        return self._probability([{r: k0[r] ^ (0 if r == self.krow else s) for r in self.chains} for s in R])


def expected_structures(ps):
    """Proposition 12: expected number of tests, the right candidate passing with
    probability 1 and the wrong ones with the probabilities ps."""
    ps = [float(p) for p in ps]
    e_r, r = 0.0, 0
    while True:
        prod = 1.0
        for p in ps:
            prod *= 1 - p ** r
        e_r += 1 - prod
        if r > 0 and 1 - prod < 1e-15:
            break
        r += 1
    return e_r + sum(1 / (1 - p) for p in ps)


def first_step(da, db, col):                 # coset (da, db, 0) + C_1
    return Coset([None, da, db, 0], col)


def second_step(dc, col):                    # coset (dc, 0, 0) + C_2
    return Coset([dc, 0, 0, None], col)


# =============================================================================================
# Lemma 11, from the formulas of the paper
# =============================================================================================

def f_ab(a, b, z):
    return S[a ^ S[b ^ S[z] ^ S[z ^ 0xf]]]


def g_ab(a, b, z):
    return S[a ^ S[b ^ S[z]]]


def table(fun, b):                           # (alpha, z) -> fun(alpha, b, z)
    return np.array([[fun(a, b, z) for z in R] for a in R], dtype=np.int64)


def rho_xyz(b0, b8, b12):
    """rho_X, rho_Y, rho_Z of the lemma, for beta = (b0, b8, b12)."""
    G0, F8, F12 = table(g_ab, b0), table(f_ab, b8), table(f_ab, b12)
    # X = sum_x p_2(g_{8,0} + f_{13,12} + c_2) + p_12(g_{8,0} + f_{13,12} + c_12)
    u = G0[:, None, :] ^ F12[None, :, :]                       # (alpha_8, alpha_13)
    rx = Fraction(int((phi(PJ[2])[parity_vector(u)] * phi(PJ[12])[parity_vector(u)]).sum()), 256 * 256)
    # Y = sum_x p_3(g_{4,0} + f_{11,8} + c_3) + p_14(g_{4,0} + f_{11,8} + c_14)
    w = G0[:, None, :] ^ F8[None, :, :]                        # (alpha_4, alpha_11)
    ry = Fraction(int((phi(PJ[3])[parity_vector(w)] * phi(PJ[14])[parity_vector(w)]).sum()), 256 * 256)
    # Z = sum_x p_1(g_{12,0} + f_{7,8} + f_{5,12} + c_1) + p_4(g_{12,0} + f_{7,8} + c_4)
    #           + p_7(g_{12,0} + f_{5,12} + c_7)                (alpha_12, alpha_7, alpha_5)
    v1 = G0[:, None, None, :] ^ F8[None, :, None, :] ^ F12[None, None, :, :]
    v4 = np.broadcast_to(G0[:, None, None, :] ^ F8[None, :, None, :], v1.shape)
    v7 = np.broadcast_to(G0[:, None, None, :] ^ F12[None, None, :, :], v1.shape)
    prod = phi(PJ[1])[parity_vector(v1)] * phi(PJ[4])[parity_vector(v4)] * phi(PJ[7])[parity_vector(v7)]
    rz = Fraction(int(prod.sum()), 4096 * 16 ** 3)
    return rx, ry, rz


def main():
    col = 0
    if "--col" in sys.argv:
        col = int(sys.argv[sys.argv.index("--col") + 1])
    t0 = time.time()
    print(f"Exact values of Proposition 4, column {col}\n")

    print("1. Constants")
    classes = {0: {0, 5, 8, 13}, 1: {1, 2, 9, 10, 11, 12}, 2: {4, 7}, 3: {3, 6, 14, 15}}
    check(all(j in classes[mod_k(COEFF[j])] for j in R),
          "classes of p_j (Eq. (2)): p_j(x) = g(alpha_j + S(x)), alpha_j = hat(rc3)+hat(rc3') mod K")
    check("".join(f"{c:x}" for c in COEFF) == "0e1b5f4209ee9f34", "nibbles of hat(rc3) + hat(rc3') = 0e1b 5f42 09ee 9f34")
    check(all(g[y ^ k] ^ g[y] == g[k] ^ g[0] for k in K for y in R), "K = <0x7, 0xf> is in LS(g)")
    if col == 0:
        check((DRC1[0], DRC1[8], DRC1[12]) == (0xc, 0x1, 0xc),
              "nibbles 0, 8, 12 of rc1 + rc1' = 0xc, 0x1, 0xc: beta_0 in 0xc + K, beta_8 + beta_12 in 0xd + K")

    if col == 0:
        print("\n2. Lemmas 9 and 10, coset (0xf, 0, 0) + C_1")
        # matrix of the lemma, row by row: f_{i,k} = f_{alpha_i, beta_k}, g_{i,k} = g_{alpha_i, beta_k}
        paper = [{(1, 12), (3, 8)}, {(12, 0), (7, 8), (5, 12)}, {(8, 0), (13, 12)}, {(4, 0), (11, 8)},
                 {(12, 0), (7, 8)}, {(11, 8)}, {(3, 8)}, {(12, 0), (5, 12)},
                 {(4, 0)}, {(1, 12)}, {(5, 12), (7, 8)}, {(13, 12)},
                 {(8, 0), (13, 12)}, {(8, 0)}, {(4, 0), (11, 8)}, {(1, 12), (3, 8)}]
        cs = first_step(0xf, 0, 0)
        expr = cs.expression()
        check(cs.chains == [0, 2, 3], "chains: beta_0 (function g), beta_8 and beta_12 (function f)")
        check(all(expr[j] == paper[j] for j in R), "nibbles of m~ = matrix of Lemma 9")
        check(all(cs.always_zero(j) for j in (0, 5, 6, 8, 9, 10, 11, 13, 15)),
              "T_j = 0 for j in {0,5,6,8,9,10,11,13,15}, for all alpha, beta, c")

        print("\n3. Lemma 11 (B = 256 values of beta)")
        B = [(b0, b8, b12) for b0 in (0xc ^ k for k in K) for b12 in R for b8 in (b12 ^ 0xd ^ k for k in K)]
        rho = {b: rho_xyz(*b) for b in B}
        even = lambda b: wt(b[0]) % 2 == 0
        check(all(rho[b][0] == rho[b][1] == (1 if even(b) else Fraction(5, 8)) for b in B),
              "rho_X(beta) = rho_Y(beta) = 1 if wt(beta_0) even, 5/8 otherwise, for each beta")
        ez = {e: sum(rho[b][2] for b in B if even(b) == e) / sum(1 for b in B if even(b) == e) for e in (True, False)}
        print(f"       E[rho_Z | wt(beta_0) even] = {ez[True]},  E[rho_Z | odd] = {ez[False]}")
        check(ez[True] == Fraction(9, 16) and ez[False] == Fraction(3, 16), "E[rho_Z | even] = 9/16, E[rho_Z | odd] = 3/16")
        corr = sum(rx * ry * rz for rx, ry, rz in rho.values()) / len(B)
        print(f"       E[(-1)^(X+Y+Z)] = {corr},  p_1 = {(1 + corr) / 2} = {float((1 + corr) / 2):.6f}")
        check(corr == Fraction(651, 2048) and (1 + corr) / 2 == Fraction(2699, 4096), "E = 651/2048, p_1 = 2699/4096")

        print("\n4. Remark 1: fixed weak key, i.e. beta_0 and eps = beta_8 + beta_12 fixed")
        fixed = {}
        for b0 in (0xc ^ k for k in K):
            for eps in (0xd ^ k for k in K):
                sub = [b for b in B if b[0] == b0 and b[1] ^ b[2] == eps]
                fixed[b0, eps] = (1 + sum(rx * ry * rz for rx, ry, rz in (rho[b] for b in sub)) / len(sub)) / 2
        for b0 in (0xc ^ k for k in K):
            print(f"       beta_0 = 0x{b0:x} (wt {'even' if wt(b0) % 2 == 0 else 'odd '}): "
                  + "  ".join(f"eps=0x{e:x}: {float(fixed[b0, e]):.4f}" for e in (0xd ^ k for k in K)))
        av = {e: sum(v for (b0, _), v in fixed.items() if (wt(b0) % 2 == 0) == e) / 8 for e in (True, False)}
        lo, hi = min(fixed.values()), max(fixed.values())
        print(f"       average: {av[True]} (even), {av[False]} (odd); range [{float(lo):.4f}, {float(hi):.4f}]")
        check(av[True] == Fraction(25, 32) and av[False] == Fraction(1099, 2048), "averages 25/32 (even) and 1099/2048 (odd)")
        check(round(float(lo), 2) == 0.53 and round(float(hi), 2) == 0.81, "range from 0.53 to 0.81")

    print(f"\n5. Proposition 4 (automatic derivation, column {col})")
    p1 = {(da, db): first_step(da, db, col).probability() for da in R for db in R}
    p2 = {dc: second_step(dc, col).probability() for dc in R}
    special1 = {(0, 0): Fraction(1), (0xf, 0): Fraction(2699, 4096),
                (0, 0xf): Fraction(296499, 524288), (0xf, 0xf): Fraction(296499, 524288)}
    special2 = {0: Fraction(1), 0xf: Fraction(43059, 65536)}
    for (da, db), v in special1.items():
        print(f"       p_1, coset (0x{da:x}, 0x{db:x}, 0) + C_1: {p1[da, db]} = {float(p1[da, db]):.6f}")
    for dc, v in special2.items():
        print(f"       p_2, coset (0x{dc:x}, 0, 0) + C_2: {p2[dc]} = {float(p2[dc]):.6f}")
    dev1 = max(abs(v - Fraction(1, 2)) for k, v in p1.items() if k not in special1)
    dev2 = max(abs(v - Fraction(1, 2)) for k, v in p2.items() if k not in special2)
    print(f"       other cosets: max |p_1 - 1/2| = {float(dev1):.2e} (252 cosets), "
          f"max |p_2 - 1/2| = {float(dev2):.2e} (14 cosets)")
    if col == 0:
        check(all(p1[k] == v for k, v in special1.items()), "p_1 = 1, 2699/4096, 296499/524288, 296499/524288")
        check(all(p2[k] == v for k, v in special2.items()), "p_2 = 1, 43059/65536")
    if col == 0:
        print("\n6. Data complexity of Section 5.1 (Proposition 12)")
        e1 = expected_structures([Fraction(2699, 4096)] + [Fraction(296499, 524288)] * 2 + [Fraction(1, 2)] * 252)
        e2 = expected_structures([Fraction(43059, 65536)] + [Fraction(1, 2)] * 14)
        print(f"       first step: {e1:.2f} structures, second step: {e2:.2f}; "
              f"data 16 x {e1 + e2:.2f} = 2^{math.log2(16 * (e1 + e2)):.2f}")
        check(round(e1, 2) == 520.96 and round(e2, 1) == 36.5 and round(math.log2(16 * (e1 + e2)), 2) == 13.12,
              "520.96 and 36.5 structures, data 2^13.12")
        e1x = expected_structures([v for k, v in p1.items() if k != (0, 0)])
        e2x = expected_structures([v for k, v in p2.items() if k != 0])
        print(f"       (with the exact p of all the wrong cosets instead of 1/2: {e1x:.2f} and {e2x:.2f})")
        # key by key: the key fixes rk1 + rc1 on the nibbles 0, 4, 8, 12 (each in rc1 + rc1' + K)
        cos = [first_step(0xf, 0, 0), first_step(0, 0xf, 0), first_step(0xf, 0xf, 0)]
        k0s = [[DRC1[4 * r] ^ k for r, k in enumerate(ks)] for ks in itertools.product(K, repeat=4)]
        ek = sum(expected_structures([c.probability_fixed_key(k0) for c in cos] + [Fraction(1, 2)] * 252)
                 for k0 in k0s) / len(k0s)
        print(f"       first step, Proposition 12 key by key, averaged over the keys: {ek:.2f}")
        check(abs(ek - 521.75) < 0.005, "521.75 structures key by key")
    print(f"\n{'All the statements are verified' if not FAILED else 'FAILED: ' + '; '.join(FAILED)}"
          f" ({time.time() - t0:.0f} s)")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
