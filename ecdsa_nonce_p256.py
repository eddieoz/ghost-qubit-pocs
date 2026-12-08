#!/usr/bin/env python3
"""ECDSA nonce weaknesses on the real NIST P-256 curve (key generated here).

  r = x([k]G) mod n,  s = k^{-1}(z + r*d) mod n.
The secret enters linearly, so a weak nonce avoids ECDLP entirely:
  1. Nonce reuse: two signatures with the same k give k, then d.
  2. Biased nonces (known low bits): an HNP lattice (LLL) recovers d.
These are implementation weaknesses, not weaknesses of P-256; a signer using
unpredictable nonces is unaffected.

Run: python3 -I ecdsa_nonce_p256.py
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

LEAK = 40             # low bits of every nonce that the attacker knows to be zero
NSIG = 18             # signatures given to the lattice attack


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


def verify(Q, msg, sig):
    r, s = sig
    z = int.from_bytes(hashlib.sha256(msg).digest(), "big")
    w = pow(s, -1, N)
    X = add(mul(z * w % N, G), mul(r * w % N, Q))
    return X is not None and X[0] % N == r


def recover_with_reuse(d, rng):
    """Two signatures over different messages that share one nonce."""
    k = rng.randrange(1, N)
    r1, s1, z1 = sign(d, b"transfer $10 to alice", k)
    _, s2, z2 = sign(d, b"transfer $10000 to mallory", k)
    k_found = (z1 - z2) * pow(s1 - s2, -1, N) % N
    d_found = (s1 * k_found - z1) * pow(r1, -1, N) % N
    forged = sign(d_found, b"transfer $1000000 to mallory", rng.randrange(1, N))[:2]
    return d_found == d, verify(mul(d, G), b"transfer $1000000 to mallory", forged)


def recover_with_lattice(sigs):
    """Hidden number problem: x_i = t_i*d + a_i (mod n) with 0 <= x_i < X = n / 2^LEAK."""
    X = N >> LEAK
    t = [pow((1 << LEAK) * s, -1, N) * r % N for r, s, z in sigs]
    a = [pow((1 << LEAK) * s, -1, N) * z % N for r, s, z in sigs]
    m = len(sigs)
    rows = [[N * N if i == j else 0 for j in range(m)] + [0, 0] for i in range(m)]
    rows.append([N * t[i] for i in range(m)] + [X, 0])
    rows.append([N * ((a[i] - X // 2) % N) for i in range(m)] + [0, X])
    for v in Matrix(rows).lll().tolist():
        v = [int(x) for x in v]
        if abs(v[-1]) == X and v[-2] % X == 0:
            cand = (v[-2] // X) * (1 if v[-1] == X else -1) % N   # w = d*u + v
            if cand:
                yield cand


def main():
    rng = random.Random(20261206)
    d = rng.randrange(1, N)
    Q = mul(d, G)
    print("key: real NIST P-256, public key x = %064x" % Q[0])

    key_ok, forged_ok = recover_with_reuse(d, rng)
    print("\n1. NONCE REUSE")
    print("   two signatures with the same nonce  -> private key recovered: %s" % key_ok)
    print("   forged signature verifies under the true public key: %s" % forged_ok)

    sigs = []   # flawed signer: the low LEAK bits of every nonce are zero
    for i in range(NSIG):
        k = rng.randrange(1, N >> LEAK) << LEAK
        sigs.append(sign(d, b"payment %d" % i, k))
    t0 = time.time()
    d_found = next((c for c in recover_with_lattice(sigs) if mul(c, G) == Q), None)
    elapsed = time.time() - t0
    print("\n2. BIASED NONCES + LLL")
    print("   %d signatures whose low %d nonce bits are known to be zero" % (NSIG, LEAK))
    print("   lattice dimension %d, reduction in %.1f s" % (NSIG + 2, elapsed))
    if d_found is None:
        raise SystemExit("lattice attack found no valid key candidate")
    print("   private key recovered: %s" % (d_found == d))
    forged = sign(d_found, b"approve contract", rng.randrange(1, N))[:2]
    lattice_forged_ok = verify(Q, b"approve contract", forged)
    print("   forged signature verifies under the true public key: %s" % lattice_forged_ok)
    print("\nA signer with unpredictable nonces is unaffected; the weakness is in")
    print("how the scheme uses its nonce, not in the curve.")
    if not (key_ok and forged_ok and d_found == d and lattice_forged_ok):
        raise SystemExit("an ECDSA nonce attack FAILED")


if __name__ == "__main__":
    main()
