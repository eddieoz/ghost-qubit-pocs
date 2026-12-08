#!/usr/bin/env python3
"""What an attacker gains IF discrete logarithms can be computed.

Contingency model, not a claim that P-256 is broken.  Every chain uses a toy
group whose discrete log really is computable here (a ~34-bit prime-order
subgroup solved by BSGS); that solver stands in for "whatever breaks the real
curve".  The surrounding mechanics are the genuine attack chain.

  Chain A  Web PKI: recover a CA key from its public key, then mint a cert.
  Chain B  Key agreement: recover one ephemeral ECDH key and decrypt a session.
  Chain C  Hybrid ECDH+KEM: breaking only the ECDH half does NOT decrypt.

Run: python3 -I attack_chain_oracle.py
"""
import hashlib
import math
import os
import random
import time

from cryptography.exceptions import InvalidTag
from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.hazmat.primitives.kdf.hkdf import HKDF
from sympy import isprime, nextprime

# Toy group of known order: y^2 = x^3 + x over F_p, p = 3 mod 4, p+1 = 4r.
p = nextprime(2 ** 36)
for _ in range(1000):
    if p % 4 == 3 and isprime((p + 1) // 4):
        break
    p = nextprime(p)
else:
    raise SystemExit("no suitable prime p found")
r = (p + 1) // 4
assert isprime(p) and isprime(r)


def inv(x, m):
    return pow(x, -1, m)


def add(Pt, Qt):
    if Pt is None:
        return Qt
    if Qt is None:
        return Pt
    x1, y1 = Pt
    x2, y2 = Qt
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    lam = ((3 * x1 * x1 + 1) * inv(2 * y1, p) if Pt == Qt
           else (y2 - y1) * inv(x2 - x1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def mul(k, Pt):
    R = None
    while k:
        if k & 1:
            R = add(R, Pt)
        Pt = add(Pt, Pt)
        k >>= 1
    return R


rng = random.Random(20261206)
G = None
for _ in range(10000):                               # generator of the order-r subgroup
    x = rng.randrange(p)
    rhs = (x ** 3 + x) % p
    if pow(rhs, (p - 1) // 2, p) != 1:
        continue
    G = mul(4, (x, pow(rhs, (p + 1) // 4, p)))
    if G is not None:
        break
else:
    raise SystemExit("no generator found")
assert mul(r, G) is None

# The "oracle": baby-step/giant-step in <G>; the table is built once.
_m = int(r ** 0.5) + 1
TABLE, R = {}, None
for j in range(_m):
    TABLE.setdefault(R, j)
    R = add(R, G)
_mG = mul(_m, G)
NEG_mG = (_mG[0], (-_mG[1]) % p)


def dlog(Q):
    """Return k with [k]G = Q, or None."""
    if Q is None:
        return 0
    cur, i = Q, 0
    while i < _m + 1:
        if cur in TABLE:
            return (i * _m + TABLE[cur]) % r
        cur = add(cur, NEG_mG)
        i += 1
    return None


def sign(d, msg):
    z = int.from_bytes(hashlib.sha256(msg).digest(), "big")
    k = rng.randrange(1, r)
    s1 = mul(k, G)[0] % r
    return s1, inv(k, r) * (z + s1 * d) % r


def verify(Q, msg, sig):
    s1, s2 = sig
    z = int.from_bytes(hashlib.sha256(msg).digest(), "big")
    w = inv(s2, r)
    X = add(mul(z * w % r, G), mul(s1 * w % r, Q))
    return X is not None and X[0] % r == s1


def issue(subject, subject_pub, issuer_name, issuer_priv):
    tbs = f"subject={subject}|key={subject_pub}|issuer={issuer_name}".encode()
    return {"tbs": tbs, "sig": sign(issuer_priv, tbs), "pub": subject_pub}


def relies(cert, ca_pub, site):
    """A relying party that trusts ca_pub: check signature and name."""
    return cert["tbs"] == f"subject={site}|key={cert['pub']}|issuer=Toy CA".encode() \
        and verify(ca_pub, cert["tbs"], cert["sig"])


def hkdf(secret):
    return HKDF(algorithm=hashes.SHA256(), length=32, salt=None, info=b"session").derive(secret)


def main():
    print("toy group: order r = %d (2^%.1f), discrete log solved by "
          "baby-step/giant-step\n" % (r, math.log2(r)))
    results = []

    # Chain A: certificate authority.
    d_ca = rng.randrange(1, r)
    ca_pub = mul(d_ca, G)
    legit = issue("legit.example", mul(rng.randrange(1, r), G), "Toy CA", d_ca)
    mallory = mul(rng.randrange(1, r), G)
    forged = issue("victim.example", mallory, "Toy CA", rng.randrange(1, r))
    print("Chain A  Web PKI")
    ok_legit = relies(legit, ca_pub, "legit.example")
    ok_no_key = not relies(forged, ca_pub, "victim.example")
    print("   legitimate certificate verifies against the CA public key:", ok_legit)
    print("   certificate minted without the CA private key is rejected:", ok_no_key)
    t0 = time.time()
    d_ca2 = dlog(ca_pub)
    forged = issue("victim.example", mallory, "Toy CA", d_ca2)
    ok_key = d_ca2 == d_ca
    ok_forged = relies(forged, ca_pub, "victim.example")
    print("   CA private key recovered from its public key:                ",
          ok_key, "(%.1f s)" % (time.time() - t0))
    print("   certificate minted WITH the recovered key is accepted:       ", ok_forged)
    results += [ok_legit, ok_no_key, ok_key, ok_forged]

    # Chain B: recorded key agreement.
    a, b = rng.randrange(1, r), rng.randrange(1, r)
    A, B = mul(a, G), mul(b, G)
    shared = mul(a, B)[0].to_bytes(32, "big")
    nonce, plaintext = os.urandom(12), b"account=alice; action=transfer; amount=1000"
    record = (A, B, nonce, AESGCM(hkdf(shared)).encrypt(nonce, plaintext, None))
    print("\nChain B  recorded ECDH session")
    wrong = mul(rng.randrange(1, r), A)[0].to_bytes(32, "big")
    try:
        AESGCM(hkdf(wrong)).decrypt(nonce, record[3], None)
        wrong_rejected = False
    except InvalidTag:
        wrong_rejected = True
    print("   decryption with a wrong shared secret: rejected (auth tag):", wrong_rejected)
    b2 = dlog(B)
    session_key = hkdf(mul(b2, A)[0].to_bytes(32, "big"))
    ok_b = b2 == b
    ok_decrypt = AESGCM(session_key).decrypt(nonce, record[3], None) == plaintext
    print("   server private key recovered from the recorded public share:", ok_b)
    print("   recorded session decrypted:", ok_decrypt)
    results += [wrong_rejected, ok_b, ok_decrypt]

    # Chain C: hybrid key agreement.
    kem = os.urandom(32)                             # stands in for the KEM shared secret
    hyb = AESGCM(hkdf(shared + kem)).encrypt(nonce, plaintext, None)
    print("\nChain C  hybrid ECDH + KEM")
    try:
        AESGCM(hkdf(mul(b2, A)[0].to_bytes(32, "big") + os.urandom(32))).decrypt(nonce, hyb, None)
        hybrid_rejected = False
    except InvalidTag:
        hybrid_rejected = True
    print("   decryption after breaking only the ECDH half: rejected --",
          "KEM half still protects the session" if hybrid_rejected else "UNEXPECTED SUCCESS")
    results.append(hybrid_rejected)

    print("\nEach chain needed ONE discrete-log computation per key; practicality at")
    print("deployed sizes depends entirely on the cost of that one step.")
    if not all(results):
        raise SystemExit("an attack-chain check FAILED")


if __name__ == "__main__":
    main()
