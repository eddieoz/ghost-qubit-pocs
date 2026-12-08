#!/usr/bin/env python3
"""Toy reproduction of the Bochum et al. subexponential-ECDLP chain
(Akshima et al., v1.0 2026-12-02): factor bases hashed from coordinates,
decompositions into m elements, and a relation matrix whose integer kernel
gives the discrete log.  Only steps 1, 2, 4, 5 are reproduced; step 3 (the
galactic tensor-contraction oracle, which depends on the unreviewed theorem)
is replaced by brute force feasible only at toy size.  At toy size the counts
also match plain randomness, so this says nothing about that theorem or about
deployed curves.  Nothing deployed is attacked.

Run: python3 -I toy_index_calculus.py
"""
import math
import random
import time
from fractions import Fraction
from sympy import isprime, nextprime

M = 2                                   # number of factor bases (paper: any 2 <= m <= s)


def inv(x, p):
    return pow(x, -1, p)


def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    lam = ((3 * x1 * x1 + a) * inv(2 * y1, p) if P == Q
           else (y2 - y1) * inv(x2 - x1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def mul(k, P, p, a):
    R = None
    while k:
        if k & 1:
            R = add(R, P, p, a)
        P = add(P, P, p, a)
        k >>= 1
    return R


def neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def count_points(p, a, b):
    sq = bytearray(p)
    for y in range(p):
        sq[y * y % p] = 1
    n = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            n += 1
        elif sq[rhs]:
            n += 2
    return n


def some_point(p, a, b):
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs and pow(rhs, (p - 1) // 2, p) == 1:
            return (x, pow(rhs, (p + 1) // 4, p))
    raise RuntimeError("no point")


def find_toy_curve():
    """A small prime-order curve: then n = r and the whole group is cyclic."""
    p = nextprime(1000)
    for _ in range(1000):
        if p % 4 != 3:                       # some_point() needs p = 3 mod 4 for square roots
            p = nextprime(p)
            continue
        for b in range(1, 500):
            n = count_points(p, 1, b)
            if isprime(n) and n >= 900:       # so that L >= max(n^(1/m), 10m) holds with room
                return p, 1, b, n
        p = nextprime(p)
    raise RuntimeError("no suitable toy curve found")


def primitive(vec):
    """Scale a rational vector to a primitive integer vector."""
    den = 1
    for v in vec:
        den = den * v.denominator // math.gcd(den, v.denominator)
    w = [int(v * den) for v in vec]
    g = 0
    for v in w:
        g = math.gcd(g, abs(v))
    return [v // g for v in w] if g else w


def left_kernel(rows):
    """A nonzero integer vector w with w * M = 0, where M has the given rows."""
    k, c = len(rows), len(rows[0])
    R = [[Fraction(v) for v in row] for row in rows]
    # C[i] expresses the current row i as a combination of the original rows.
    C = [[Fraction(int(i == j)) for j in range(k)] for i in range(k)]
    pivot_at = {}                            # column -> index of the row pivoting there
    i = 0
    while i < k:
        j = 0
        while j < c and R[i][j] == 0:
            j += 1
        if j == c:                           # row i vanished: C[i] is a kernel vector
            return primitive(C[i])
        if j in pivot_at:
            t = pivot_at[j]
            f = R[i][j] / R[t][j]
            R[i] = [x - f * y for x, y in zip(R[i], R[t])]
            C[i] = [x - f * y for x, y in zip(C[i], C[t])]
        else:
            pivot_at[j] = i
            i += 1
    raise RuntimeError("no kernel vector")


def encode(P, p):
    """Injective map G -> {0,1}^ell as the paper assumes (identity bit, x, y)."""
    return 1 if P is None else 2 * (P[0] * p + P[1])


def main():
    rng = random.Random(20261206)
    p, a, b, n = find_toy_curve()
    G = some_point(p, a, b)
    assert mul(n, G, p, a) is None
    r = n                                   # prime order, so <G> = E(F_p)

    # Definition 8: hashed factor bases on the point encoding.
    ell = encode((p - 1, p - 1), p).bit_length()
    h = nextprime(2 ** ell - 1)
    assert 2 ** ell <= h < 2 ** (ell + 1)
    L0 = max(round(n ** (1 / M)), 10 * M)
    tau = -(-h * L0 // n)                   # ceil(h * L0 / n)
    L = n * tau / h                         # expected factor-base size
    alpha = [rng.randrange(1, h) for _ in range(M)]
    beta = [rng.randrange(h) for _ in range(M)]

    def H(i, e):
        return (alpha[i] * e + beta[i]) % h

    # The paper never lists its factor bases; the oracle tests membership.  At
    # toy size we simply enumerate the whole group once.
    group = [mul(k, G, p, a) for k in range(n)]
    enum = [encode(P, p) for P in group]
    factor = [[P for P, e in zip(group, enum) if H(i, e) < tau] for i in range(M)]
    members = [{encode(P, p) for P in factor[i]} for i in range(M)]

    def decompose(R):
        """Brute-force stand-in for the contraction oracle (Lemma 11)."""
        for A1 in factor[0]:
            A2 = add(R, neg(A1, p), p, a)
            if encode(A2, p) in members[1]:
                return A1, A2
        return None

    # Lemma 10 (coverage), measured.
    sample = [mul(rng.randrange(1, n), G, p, a) for _ in range(400)]
    covered = sum(decompose(R) is not None for R in sample)

    # What Lemma 10 and Lemma 14 actually promise: averaged over random choices
    # of the hashes, coverage is above 2/5; and with probability above 1/4 a
    # choice is "good", meaning at least 1/5 of targets decompose.  Neither
    # promises coverage above 2/5 for every choice.
    cov = []
    for _ in range(60):
        al = [rng.randrange(1, h) for _ in range(M)]
        be = [rng.randrange(h) for _ in range(M)]
        sub = [[P for P, e in zip(group, enum) if (al[i] * e + be[i]) % h < tau] for i in range(M)]
        keys = [{encode(P, p) for P in sub[i]} for i in range(M)]
        hit = sum(any(encode(add(R, neg(A1, p), p, a), p) in keys[1] for A1 in sub[0])
                  for R in sample[:150])
        cov.append(hit / 150)

    # Figure 7: one trial.
    xi = rng.randrange(1, n)
    Q = mul(xi, G, p, a)
    K0 = math.floor(10 * M * L) + 1
    B = 20 * K0
    rel, attempts = [], 0
    for _ in range(B):
        u, v = rng.randrange(r), rng.randrange(r)
        R = add(mul(u, G, p, a), mul(v, Q, p, a), p, a)
        attempts += 1
        d = decompose(R)
        if d is not None:
            rel.append((u, v) + d)
        if len(rel) == K0:
            break
    cols = sorted({(i, encode(row[2 + i], p)) for row in rel for i in range(M)})
    index = {c: j for j, c in enumerate(cols)}
    Mx = []
    for row in rel:
        z = [0] * len(cols)
        for i in range(M):
            z[index[(i, encode(row[2 + i], p))]] += 1
        Mx.append(z)

    t0 = time.time()
    lam = left_kernel(Mx[:len(cols) + 1])   # |C|+1 rows always have a kernel vector
    lam_full = lam + [0] * (len(rel) - len(lam))
    U = sum(l * row[0] for l, row in zip(lam_full, rel))
    V = sum(l * row[1] for l, row in zip(lam_full, rel))
    kernel_ok = all(sum(l * x for l, x in zip(lam_full, col)) == 0 for col in zip(*Mx))
    found = (-U * inv(V % r, r)) % r if math.gcd(V, r) == 1 else None

    print("curve             : y^2 = x^3 + x + %d over F_%d, prime order n = r = %d" % (b, p, n))
    print("parameters        : m = %d, h = %d, tau = %d, expected factor-base size L = %.1f"
          % (M, h, tau, L))
    print("factor bases      : |F1| = %d, |F2| = %d  (hashes of point coordinates; no smoothness)"
          % (len(factor[0]), len(factor[1])))
    print("Lemma 10 coverage : %d/%d = %.3f of random targets decompose  (paper: > %.3f; "
          "second-moment bound %.3f)"
          % (covered, len(sample), covered / len(sample), 2 / 5, 1 / (1 + math.exp(M / L))))
    mean_cov = sum(cov) / len(cov)
    good = sum(c >= 1 / 5 for c in cov) / len(cov)
    print("over 60 hash choices: mean coverage %.3f (lemma 10: > %.3f) %s;  fraction of "
          "'good' choices %.2f (lemma 14: > %.2f) %s;  worst %.3f"
          % (mean_cov, 2 / 5, "OK" if mean_cov > 2 / 5 else "BELOW THE BOUND",
             good, 1 / 4, "OK" if good > 1 / 4 else "BELOW THE BOUND", min(cov)))
    print("Figure 7 trial   : K0 = %d relations from %d targets" % (K0, attempts))
    print("matrix            : %d rows x %d columns, |C| < K0 is %s"
          % (len(rel), len(cols), len(cols) < K0))
    print("kernel            : lambda^T M = 0 over the integers: %s" % kernel_ok)
    print("secret xi         : %d" % xi)
    print("recovered xi      : %s  ->  %s" % (found, "RECOVERED" if found == xi else "FAILED"))
    print("linear algebra    : %.2f s" % (time.time() - t0))
    print()
    if found != xi or not kernel_ok:
        raise SystemExit("index-calculus DLP recovery FAILED")
    print("What this shows: an independent implementation agrees with the paper's steps that")
    print("do not depend on the contraction oracle, at a size where brute force can replace it.")
    print("What it does not show: anything about that oracle, which is the paper's novel")
    print("content and the only reason the attack is impractical.  The decomposition counts")
    print("above agree with the paper's lemmas, but at toy size they are also what plain")
    print("randomness would predict.")


if __name__ == "__main__":
    main()
