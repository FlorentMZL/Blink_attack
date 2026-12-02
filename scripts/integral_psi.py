#!/usr/bin/env python3
"""Exhaustive checks of Proposition 13 (integral properties of the sums of the
functions psi_u, Appendix of Section 5.2), of the computation in its proof, of the remark that
follows it, and of Lemma 14.

    python3 scripts/integral_psi.py          (a few seconds, no dependency)

psi_u(x) = S(u_3 + S(u_2 + S(u_1 + S(u_0 + x)))). A multiset X of elements of F_2^4 has
  D_2^4       if XOR_{x in X} x^u = 0 for every u with wt(u) <= 2 (x^u = prod_{i : u_i = 1} x_i),
  D(u, v)     if XOR_{x in X} x^u = XOR_{x in X} x^v,
  D*          if it has D_2^4 and D(0xb, 0xe).
In the three items of the proposition the functions share u_0 and u_1, and the change of variable
z = S(u_1 + S(u_0 + x)) is a permutation of F_2^4: the multisets are the same as with
psi_u replaced by z -> S(u_3 + S(u_2 + z)), which is what is enumerated below (all the values of
u_2, u_3, and of the parameters of the other functions).
"""
import sys

R = range(16)
S = [0x1, 0x0, 0x9, 0x3, 0x8, 0x5, 0xe, 0x7, 0x4, 0x2, 0xc, 0xb, 0xa, 0xf, 0x6, 0xd]  # Blink S-box
wt = lambda v: bin(v).count("1")
mono = lambda x, u: int(x & u == u)                       # x^u
LOW = [u for u in R if wt(u) <= 2]
FAILED = []


def check(ok, what):
    print(f"  [{'ok' if ok else 'FAILED'}] {what}")
    if not ok:
        FAILED.append(what)


def has_D24(X):
    return all(sum(mono(x, u) for x in X) % 2 == 0 for u in LOW)


def has_Dbe(X):
    return sum(mono(x, 0xb) for x in X) % 2 == sum(mono(x, 0xe) for x in X) % 2


def indicator(X):                                         # 1_X as a 16-bit mask
    m = 0
    for x in X:
        m ^= 1 << x
    return m


def psi2(u2, u3):                                         # z -> S(u_3 + S(u_2 + z))
    return [S[u3 ^ S[u2 ^ z]] for z in R]


def main():
    print("Proposition 13, Lemma 14 and the remark after the proposition\n")

    print("1. psi_u is balanced")
    check(all(sorted(S[u3 ^ S[u2 ^ S[u1 ^ S[u0 ^ x]]]] for x in R) == list(R)
              for u0 in R for u1 in R for u2 in R for u3 in R), "psi_u is a permutation for all u")

    print("\n2. v_0 = u_0, v_1 = u_1, v_2 in {u_2, u_2 + 0xf}: (psi_u + psi_v)(F_2^4) has D*")
    ok = True
    for u2 in R:
        for v2 in (u2, u2 ^ 0xf):
            for u3 in R:
                A = psi2(u2, u3)
                for v3 in R:
                    B = psi2(v2, v3)
                    X = [a ^ b for a, b in zip(A, B)]
                    ok &= has_D24(X) and has_Dbe(X)
    check(ok, "for all u_2, v_2, u_3, v_3 (8192 cases)")
    lin5 = indicator([y for y in R if wt(0x5 & y) % 2])       # y -> 0x5 . y
    ind = {indicator([S[u3 ^ S[z]] ^ S[v3 ^ S[z ^ 0xf]] for z in R]) for u3 in R for v3 in R}
    check(ind <= {0, lin5}, "proof: over the 2^8 values of (u_3, v_3), 1_X is 0 or y -> 0x5 . y")

    print("\n3. t_2 + u_2, v_2 + u_2 in {0, 0xf}: (psi_t + psi_u + psi_v)(F_2^4) has D_2^4")
    ok, n = True, 0
    for u2 in R:
        for t2 in (u2, u2 ^ 0xf):
            for v2 in (u2, u2 ^ 0xf):
                T = [psi2(t2, a) for a in R]
                U = [psi2(u2, a) for a in R]
                V = [psi2(v2, a) for a in R]
                for t3 in R:
                    for u3 in R:
                        TU = [a ^ b for a, b in zip(T[t3], U[u3])]
                        for v3 in R:
                            ok &= has_D24([a ^ b for a, b in zip(TU, V[v3])])
                            n += 1
    check(ok, f"for all u_2, t_2, v_2, t_3, u_3, v_3 ({n} cases)")

    print("\nRemark: t_2 = u_2 = v_2, the multiset has D(0xb, 0xe) for 2560 of the 2^12 values of (t_3, u_3, v_3)")
    counts = set()
    for u2 in R:
        P = [psi2(u2, a) for a in R]
        c = 0
        for t3 in R:
            for u3 in R:
                TU = [a ^ b for a, b in zip(P[t3], P[u3])]
                for v3 in R:
                    c += has_Dbe([a ^ b for a, b in zip(TU, P[v3])])
        counts.add(c)
    print(f"       number of (t_3, u_3, v_3) with D(0xb, 0xe), for each of the 16 values of u_2: {sorted(counts)}")
    check(counts == {2560}, "2560 out of 4096, i.e. 5/8, whatever u_2")

    print("\nLemma 14, on the 2^16 Boolean functions 1_X")
    affine = {}                                           # mask -> (a, eps)
    for a in R:
        for e in (0, 1):
            affine[sum(1 << y for y in R if (wt(a & y) + e) % 2)] = (a, e)
    sums = lambda m, u: sum(1 for y in R if m >> y & 1 and mono(y, u)) % 2
    ok1 = ok2 = True
    for m in range(1 << 16):
        d24 = all(sums(m, u) == 0 for u in LOW)
        ok1 &= d24 == (m in affine)
        if m in affine:
            a = affine[m][0]
            ok2 &= (sums(m, 0xb) == sums(m, 0xe)) == ((a & 1) == (a >> 2 & 1))
    check(ok1, "X has D_2^4 iff 1_X is affine")
    check(ok2, "if 1_X(y) = a . y + eps, X has D(0xb, 0xe) iff a_0 = a_2")
    w = lambda y: mono(y, 0xb) ^ mono(y, 0xe)
    check([sum((y >> i & 1) & w(y) for y in R) % 2 for i in range(4)] == [1, 0, 1, 0],
          "XOR_y y_i w(y) = 1 iff i in {0, 2}, with w(y) = y^0xb + y^0xe")

    print(f"\n{'All the statements are verified' if not FAILED else 'FAILED: ' + '; '.join(FAILED)}")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
