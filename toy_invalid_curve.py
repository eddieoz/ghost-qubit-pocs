#!/usr/bin/env python3
"""Invalid-curve ECDH attack on a toy curve (F_10007); no deployed key attacked.

Point addition uses a but never b, so a party that multiplies an incoming point
by d without checking it lies on its own curve leaks d mod q from points of
small order q on sibling curves; CRT recovers d.  Precondition: missing point
validation (X25519 clamping / TLS point checks prevent it).

Run: python3 -I toy_invalid_curve.py
"""
import random
from sympy import isprime

P, A = 10007, 1
MAX_POINT_TRIES = 1000000   # q-torsion points are ~1/P of random points


def inv(x):
    return pow(x, -1, P)


def add(U, V):
    if U is None:
        return V
    if V is None:
        return U
    x1, y1 = U
    x2, y2 = V
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    lam = ((3 * x1 * x1 + A) * inv(2 * y1) if U == V else (y2 - y1) * inv(x2 - x1)) % P
    x3 = (lam * lam - x1 - x2) % P
    return (x3, (lam * (x1 - x3) - y1) % P)


def mul(k, U):
    R = None
    while k:
        if k & 1:
            R = add(R, U)
        U = add(U, U)
        k >>= 1
    return R


def count_points(b):
    sq = bytearray(P)
    for y in range(P):
        sq[y * y % P] = 1
    n = 1
    for x in range(P):
        rhs = (x * x * x + A * x + b) % P
        if rhs == 0:
            n += 1
        elif sq[rhs]:
            n += 2
    return n


def small_order_point(q, rng):
    """A point of order exactly q (q prime or 4) on some curve y^2 = x^3 + A x + b'."""
    prime = min(pr for pr in range(2, q + 1) if q % pr == 0)
    for _ in range(MAX_POINT_TRIES):
        x, y = rng.randrange(P), rng.randrange(P)
        Pt = (x, y)
        if mul(q, Pt) is None and mul(q // prime, Pt) is not None:
            return Pt, (y * y - x * x * x - A * x) % P
    raise RuntimeError("no small-order point found")


def victim(Pt, d):
    """A careless ECDH implementation: multiplies any incoming point by d."""
    return mul(d, Pt)


def main():
    rng = random.Random(20261206)
    b = r = None
    for c in range(1, 200):
        n = count_points(c)
        if isprime(n) and n > 1000:
            b, r = c, n
            break
    if b is None:
        raise SystemExit("no suitable victim curve found")
    d = rng.randrange(1, r)
    print("victim curve: y^2 = x^3 + x + %d over F_%d, secret d = %d (order %d)"
          % (b, P, d, r))

    residues, modulus = [], 1
    for q in (4, 3, 5, 7, 11, 13):                 # pairwise coprime; product 60060 > r
        Pt, b_other = small_order_point(q, rng)
        assert mul(q, Pt) is None
        shared = victim(Pt, d)
        e = next(i for i in range(q) if mul(i, Pt) == shared)   # = d mod q
        residues.append(e)
        modulus *= q
        print("  sent a point of order %2d from the curve b' = %5d: learned d mod %2d = %d"
              % (q, b_other, q, e))
        if modulus > r:
            break

    crt, m = 0, 1                                   # Chinese remainder theorem
    for e, q in zip(residues, (4, 3, 5, 7, 11, 13)):
        crt += ((e - crt) % q) * pow(m, -1, q) % q * m
        m *= q
    print("recovered d = %d -> %s" % (crt, "RECOVERED" if crt == d else "FAILED"))
    if crt != d:
        raise SystemExit("invalid-curve attack FAILED to recover d")


if __name__ == "__main__":
    main()
