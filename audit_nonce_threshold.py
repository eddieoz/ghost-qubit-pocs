#!/usr/bin/env python3
"""G-14: map the ECDSA biased-nonce threshold on real P-256.

The PoC ecdsa_nonce_p256.py shows one working point (18 signatures, 40 known
zero nonce bits).  This varies the two parameters, records where the HNP
lattice succeeds, and reports the thresholds computed from those results.

Run: python3 -I audit_nonce_threshold.py   (needs sympy)
"""
import hashlib
import random
import time

from sympy import Matrix

# Standard NIST P-256 parameters (FIPS 186-4).
P = 0xFFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF
A = P - 3
N = 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551
G = (0x6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296,
     0x4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5)

TRIALS = 2
POC_LEAK, POC_NSIG = 40, 18


def add(Pt, Qt):
    if Pt is None:
        return Qt
    if Qt is None:
        return Pt
    x1, y1 = Pt
    x2, y2 = Qt
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    lam = ((3 * x1 * x1 + A) * pow(2 * y1, -1, P) if Pt == Qt
           else (y2 - y1) * pow(x2 - x1, -1, P)) % P
    x3 = (lam * lam - x1 - x2) % P
    return (x3, (lam * (x1 - x3) - y1) % P)


def mul(k, Pt):
    R = None
    while k:
        if k & 1:
            R = add(R, Pt)
        Pt = add(Pt, Pt)
        k >>= 1
    return R


def sign(d, msg, k):
    z = int.from_bytes(hashlib.sha256(msg).digest(), "big")
    r = mul(k, G)[0] % N
    s = pow(k, -1, N) * (z + r * d) % N
    return r, s, z


def recover_with_lattice(sigs, leak):
    X = N >> leak
    t = [pow((1 << leak) * s, -1, N) * r % N for r, s, z in sigs]
    a = [pow((1 << leak) * s, -1, N) * z % N for r, s, z in sigs]
    m = len(sigs)
    rows = [[N * N if i == j else 0 for j in range(m)] + [0, 0] for i in range(m)]
    rows.append([N * t[i] for i in range(m)] + [X, 0])
    rows.append([N * ((a[i] - X // 2) % N) for i in range(m)] + [0, X])
    for v in Matrix(rows).lll().tolist():
        v = [int(x) for x in v]
        if abs(v[-1]) == X and v[-2] % X == 0:
            cand = (v[-2] // X) * (1 if v[-1] == X else -1) % N
            if cand:
                yield cand


def attempt(leak, nsig, seed):
    rng = random.Random(seed)
    d = rng.randrange(1, N)
    Q = mul(d, G)
    sigs = []
    for i in range(nsig):
        k = rng.randrange(1, N >> leak) << leak
        sigs.append(sign(d, b"payment %d" % i, k))
    try:
        cand = next(c for c in recover_with_lattice(sigs, leak) if mul(c, G) == Q)
        return cand == d
    except StopIteration:
        return False


def main():
    print("=== ECDSA biased-nonce threshold on real P-256 ===")
    print(f"curve order bits: {N.bit_length()}; trials per point: {TRIALS}")
    print("assumption: the low `leak` bits of every nonce are known zero\n")

    print("A. fixed 18 signatures, vary known zero bits")
    print(f"{'leak':>5} {'success':>8} {'time_s':>8}")
    rows_a = []
    for leak in (8, 12, 16, 20, 24, 28, 32, 36, 40, 44):
        wins = 0
        t0 = time.time()
        for trial in range(TRIALS):
            wins += attempt(leak, 18, 9000 + leak * 10 + trial)
        elapsed = time.time() - t0
        rows_a.append((leak, wins))
        print(f"{leak:>5} {wins:>4}/{TRIALS} {elapsed:>8.1f}")

    print("\nB. fixed 40 known zero bits, vary number of signatures")
    print(f"{'nsig':>5} {'success':>8} {'time_s':>8}")
    rows_b = []
    for nsig in (4, 6, 8, 10, 12, 14, 16, 18):
        wins = 0
        t0 = time.time()
        for trial in range(TRIALS):
            wins += attempt(40, nsig, 7000 + nsig * 10 + trial)
        elapsed = time.time() - t0
        rows_b.append((nsig, wins))
        print(f"{nsig:>5} {wins:>4}/{TRIALS} {elapsed:>8.1f}")

    thr_a = next((leak for leak, wins in rows_a if wins == TRIALS), None)
    thr_b = next((nsig for nsig, wins in rows_b if wins == TRIALS), None)
    print("\n=== observed thresholds (computed from the tables above) ===")
    print(f"18 signatures: first leak with {TRIALS}/{TRIALS} successes: {thr_a}")
    print(f"40 known bits: first signature count with {TRIALS}/{TRIALS} successes: {thr_b}")
    print(f"published PoC point: {POC_NSIG} x {POC_LEAK} = "
          f"{POC_NSIG * POC_LEAK} known bits")
    print("The severity claim needs a real signer leaking that many low nonce")
    print("bits (or reusing a nonce); a correct signer is unaffected.  This is")
    print("an implementation assumption, not a curve break.")


if __name__ == "__main__":
    main()
