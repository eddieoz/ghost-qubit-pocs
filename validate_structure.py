#!/usr/bin/env python3
"""Check whether suspicious curves satisfy the precondition of any known
ECDLP attack that beats sqrt(n):

  Pohlig-Hellman   smooth group order
  Smart / SSSA     #E(F_p) == p                    (trace t == 1)
  MOV / Frey-Ruck  small embedding degree k        (p^k == 1 mod n, k small)
  Weil descent     extension field                 (all targets are prime fields)
  GLV / CM         j in {0,1728} / small CM disc  (constant factor only, never
                   changes the exponent; reported separately)

Weierstrass curves are loaded from the installed OpenSSL; Curve25519 uses its
RFC 7748 Montgomery constants mapped to short-Weierstrass form.

Run: python3 -I validate_structure.py
"""
import math
import os
import re
import subprocess
from math import isqrt
from sympy import isprime

OPENSSL_BIN = os.environ.get("OPENSSL_BIN", "openssl")
OPENSSL_CURVES = {"P-256": "prime256v1", "P-384": "secp384r1",
                  "P-521": "secp521r1", "secp256k1": "secp256k1"}
CURVE25519 = dict(kind="montgomery", A=486662, h=8, p=2**255 - 19,
                  n=2**252 + 27742317777372353535851937790883648493)

EMBED_BOUND = 10**6
CM_BOUND = 10**6
SMALL_PRIME_BOUND = 10**5
HEX_LINE = re.compile(r"^\s*((?:[0-9a-f]{2}:?)+)\s*$")


def openssl_curve(name):
    text = subprocess.run([OPENSSL_BIN, "ecparam", "-name", name, "-param_enc",
                           "explicit", "-text", "-noout"],
                          capture_output=True, text=True, check=True).stdout
    lines = text.splitlines()

    def collect(label):
        try:
            start = next(i for i, line in enumerate(lines) if line.startswith(label))
        except StopIteration:
            raise SystemExit(f"openssl ecparam output lacks {label!r}; "
                             "this parser targets OpenSSL 1.1.1 text output")
        inline = lines[start][len(label):].strip().rstrip(":").strip()
        if inline:
            return inline.split()[0].replace(":", "")
        out = ""
        for line in lines[start + 1:]:
            m = HEX_LINE.match(line)
            if not m:
                break
            out += m.group(1).replace(":", "")
        return out

    gen = collect("Generator (uncompressed)")
    if not gen.startswith("04") or len(gen) <= 4:
        raise SystemExit("unexpected Generator (uncompressed) format in ecparam output")
    half = (len(gen) - 2) // 2
    return dict(p=int(collect("Prime:"), 16), a=int(collect("A:"), 16),
                b=int(collect("B:"), 16), n=int(collect("Order:"), 16), h=1,
                G=(int(gen[2:2 + half], 16), int(gen[2 + half:], 16)))


def inv(x, p):
    return pow(x, -1, p)


def on_curve(P, p, a, b):
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x * x + a * x + b)) % p == 0


def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + a) * inv(2 * y1, p) % p
    else:
        lam = (y2 - y1) * inv(x2 - x1, p) % p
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


def to_weierstrass(c):
    p = c["p"]
    if c.get("kind") != "montgomery":
        return p, c["a"] % p, c["b"] % p, c["G"]
    A = c["A"]
    # v^2 = u^3 + A u^2 + u with u = x - A/3 gives y^2 = x^3 + a x + b.
    a = (1 - A * A * inv(3, p)) % p
    b = (2 * A ** 3 * inv(27, p) - A * inv(3, p)) % p
    x = (9 + A * inv(3, p)) % p
    rhs = (x ** 3 + a * x + b) % p
    y = pow(rhs, (p + 3) // 8, p)
    if y * y % p != rhs:
        y = y * pow(2, (p - 1) // 4, p) % p
    assert y * y % p == rhs, "base point not on the Weierstrass image"
    return p, a, b, (x, y)


def describe_order(N):
    """Trial-divide N; return (description, fully-factored-by-small-primes)."""
    small, m = {}, N
    d = 2
    while d <= SMALL_PRIME_BOUND and d * d <= m:
        while m % d == 0:
            small[d] = small.get(d, 0) + 1
            m //= d
        d += 1 if d == 2 else 2
    parts = [f"{q}^{e}" if e > 1 else str(q) for q, e in sorted(small.items())]
    parts.append(f"{m.bit_length()}-bit {'prime' if isprime(m) else 'cofactor, no factor <= 10^5'}")
    return " x ".join(parts), m == 1


def cm_discriminant(t, p):
    """Return |D_K| for the CM order, or None if |D_K| > 4*CM_BOUND."""
    D = abs(t * t - 4 * p)
    M = D if t % 2 else D // 4
    for m in range(1, CM_BOUND + 1):
        if M % m == 0 and isqrt(M // m) ** 2 == M // m:
            # D_K = -m when m == 3 mod 4, else -4m (a fundamental discriminant).
            return m if m % 4 == 3 else 4 * m
    return None


def embedding_degree(p, n):
    x = p % n
    for k in range(1, EMBED_BOUND + 1):
        if x == 1:
            return k
        x = x * p % n
    return None


def check(name, c):
    p, a, b, G = to_weierstrass(c)
    n, h = c["n"], c.get("h", 1)
    print(f"== {name} ==")
    print(f"  p: {p.bit_length()} bits, prime: {isprime(p)}")
    print(f"  n: {math.log2(n):.3f} bits (log2), prime: {isprime(n)}")
    nG = mul(n, G, p, a)
    print(f"  G on curve: {on_curve(G, p, a, b)};  n*G == O: {nG is None}")
    if h > 1:
        print(f"  cofactor {h}: (h*n)*G == O: {mul(h * n, G, p, a) is None}; "
              f"order of G is {'h*n' if nG is not None else 'n'}")
    t = p + 1 - h * n
    print(f"  trace t: {abs(t).bit_length()} bits, t = {t}")
    print(f"  Hasse |t| <= 2*sqrt(p): {abs(t) <= 2 * isqrt(p)}")
    smart = t == 1
    print(f"  PRECONDITION Smart/SSSA (anomalous, t == 1): {smart}")
    k = embedding_degree(p, n)
    mov = k is not None
    print(f"  PRECONDITION MOV (embedding degree): "
          f"{k if mov else f'> {EMBED_BOUND}'}")
    order_text, smooth = describe_order(h * n)
    print(f"  group order used for DLP: {order_text}")
    print(f"  quadratic twist order: {describe_order(p + 1 + t)[0]}")
    j = 1728 * 4 * pow(a, 3, p) * inv(4 * pow(a, 3, p) + 27 * pow(b, 2, p), p) % p
    j_bits = f"{math.log2(j):.1f} bits" if j else "0 (j = 0)"
    print(f"  j-invariant: {j_bits}; j == 0: {j == 0}; j == 1728: {j == 1728}")
    dk = cm_discriminant(t, p)
    print(f"  GLV small CM discriminant: "
          f"{'|D_K| = ' + str(dk) if dk else f'none with |D_K| <= 4*{CM_BOUND}'}")
    weil = not isprime(p)
    print(f"  field: {'extension' if weil else 'prime'}; "
          f"Weil-descent precondition: {weil}")
    print()
    return dict(pohlig=smooth, smart=smart, mov=mov, weil=weil, j0=(j == 0))


def main():
    curves = {name: openssl_curve(ov) for name, ov in OPENSSL_CURVES.items()}
    curves["Curve25519 (+Ed25519)"] = CURVE25519
    verdicts = {name: check(name, c) for name, c in curves.items()}
    print("Computed preconditions for attacks that beat sqrt(n):")
    flagged = {}
    for name, v in verdicts.items():
        present = [k for k in ("pohlig", "smart", "mov", "weil") if v[k]]
        print(f"  {name}: " + ", ".join(f"{k}={v[k]}" for k in ("pohlig", "smart", "mov", "weil")))
        if present:
            flagged[name] = present
    if flagged:
        for name, present in flagged.items():
            print(f"  {name}: precondition PRESENT: {', '.join(present)}")
        raise SystemExit("a structured-attack precondition is PRESENT")
    print(f"All {len(verdicts)} curves: every tested precondition ABSENT.")
    for name, v in verdicts.items():
        if v["j0"]:
            print(f"  {name}: j = 0 (constant-factor GLV speed-up only; exponent unchanged)")


if __name__ == "__main__":
    main()
