#!/usr/bin/env python3
"""Every known classical ECDLP attack that beats sqrt(n) needs a structural
precondition.  Each section below builds a TINY curve that HAS the precondition,
runs the genuine attack on it, and recovers the discrete log.

The companion script validate_structure.py shows that P-256, P-384, P-521,
secp256k1 and Curve25519 satisfy NONE of these preconditions.

  1. Pohlig-Hellman  : smooth group order        -> work ~ sqrt(largest prime factor)
  2. Smart / SSSA    : #E(F_p) == p (anomalous)  -> polynomial time
  3. MOV / Frey-Ruck : small embedding degree    -> the DLP moves into a finite
                       field, where subexponential index calculus applies

All curves here are toys over small primes.  Nothing deployed is attacked.

Run: python3 -I toy_structured_attacks.py
"""
import math
import random
from sympy import factorint, isprime

P0, A0 = 10007, 1          # toy field size and x-coefficient for sections 1-2


def inv(x, p):
    return pow(x, -1, p)


def neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def add(P, Q, p, a):
    """Point addition on y^2 = x^3 + a x + b over F_p (None is the identity)."""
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


def random_point(p, a, b, rng):
    for _ in range(10000):
        x = rng.randrange(p)
        rhs = (x * x * x + a * x + b) % p
        if rhs and pow(rhs, (p - 1) // 2, p) == 1:
            return (x, pow(rhs, (p + 1) // 4, p))
    raise RuntimeError("no random point found")


def pow_op(mul_op, ident, g, e):
    R = ident
    while e:
        if e & 1:
            R = mul_op(R, g)
        g = mul_op(g, g)
        e >>= 1
    return R


def bsgs(mul_op, ident, g, h, order):
    """Solve g^x = h in a cyclic group of order `order` (tiny orders only)."""
    m = math.isqrt(order) + 1
    table, R = {}, ident
    for j in range(m):
        table.setdefault(R, j)
        R = mul_op(R, g)
    step = pow_op(mul_op, ident, pow_op(mul_op, ident, g, order - 1), m)   # g^(-m)
    cur = h
    for i in range(m):
        if cur in table:
            return (i * m + table[cur]) % order
        cur = mul_op(cur, step)
    raise RuntimeError("no discrete log")


def find_curves():
    """Toy curves over F_10007: one with smooth order, one that is anomalous."""
    smooth = anomalous = None
    for b in range(1, 3000):
        n = count_points(P0, A0, b)
        if smooth is None and n > 4000 and max(factorint(n)) <= 200:
            smooth = (b, n)
        if anomalous is None and n == P0:
            anomalous = (b, n)
        if smooth and anomalous:
            return smooth, anomalous
    raise RuntimeError("none found")


def pohlig_hellman(b, N, k_secret):
    rng = random.Random(2026)
    fac = factorint(N)
    for _ in range(10000):                                  # random points until one generates
        G = random_point(P0, A0, b, rng)
        if all(mul(N // q, G, P0, A0) is not None for q in fac):
            break
    else:
        raise RuntimeError("no generator point found")
    Q = mul(k_secret, G, P0, A0)
    k, M, work = 0, 1, 0                       # Chinese remainder, incremental
    for q, e in sorted(fac.items()):
        qe = q ** e
        Pq, R, x = mul(N // qe, G, P0, A0), mul(N // qe, Q, P0, A0), 0
        G1 = mul(qe // q, Pq, P0, A0)          # element of order q
        for j in range(e):
            T = mul(q ** (e - 1 - j), R, P0, A0)        # = (j-th base-q digit) * G1
            d = bsgs(lambda U, V: add(U, V, P0, A0), None, G1, T, q)
            work += math.isqrt(q)
            x += d * q ** j
            R = add(R, neg(mul(d * q ** j, Pq, P0, A0), P0), P0, A0)
        t = (x - k) * inv(M, qe) % qe
        k += t * M
        M *= qe
    return k, max(fac), work


def smart_attack(p, a, b, Pt, Qt, prec=40):
    """Smart (1999): on an anomalous curve (#E = p) the ECDLP is polynomial time.

    psi(T) = (x/y of [p]T~) / p mod p, with T~ any p-adic lift of T, is a group
    homomorphism injecting E(F_p) into F_p^+.  So k = psi(Q) / psi(P) mod p.
    Arithmetic is done modulo p^prec in Jacobian coordinates (no inversions).
    """
    m = p ** prec
    INF = (1, 1, 0)

    def lift(T):
        x, y0 = T
        R = (x ** 3 + a * x + b) % m
        y, mod = y0 % p, p
        while mod < m:                            # Hensel-lift y to precision p^prec
            newmod = min(m, mod * mod)
            f = (y * y - R) % newmod
            y = (y - f * pow(2 * y, -1, newmod)) % newmod
            mod = newmod
        assert (y * y - R) % m == 0
        return (x % m, y, 1)

    def dbl(T):
        X1, Y1, Z1 = T
        A, B = X1 * X1 % m, Y1 * Y1 % m
        C = B * B % m
        D = 2 * ((X1 + B) * (X1 + B) - A - C) % m
        E = (3 * A + a * pow(Z1, 4, m)) % m
        F = E * E % m
        X3 = (F - 2 * D) % m
        return (X3, (E * (D - X3) - 8 * C) % m, 2 * Y1 * Z1 % m)

    def addj(T, U):
        if T[2] == 0:
            return U
        if U[2] == 0:
            return T
        Z1Z1, Z2Z2 = T[2] * T[2] % m, U[2] * U[2] % m
        U1, U2 = T[0] * Z2Z2 % m, U[0] * Z1Z1 % m
        S1, S2 = T[1] * U[2] % m * Z2Z2 % m, U[1] * T[2] % m * Z1Z1 % m
        if U1 == U2:
            return INF if S1 != S2 else dbl(T)    # U = -T  or  U = T
        H, r = (U2 - U1) % m, (S2 - S1) % m
        H2 = H * H % m
        H3, U1H2 = H2 * H % m, U1 * H2 % m
        X3 = (r * r - H3 - 2 * U1H2) % m
        return (X3, (r * (U1H2 - X3) - S1 * H3) % m, T[2] * U[2] % m * H % m)

    def mulj(k, T):
        R = INF
        while k:
            if k & 1:
                R = addj(R, T)
            T = dbl(T)
            k >>= 1
        return R

    def psi(T):
        X, Y, Z = mulj(p, lift(T))
        assert Z % p == 0                        # [p]T~ reduces to O mod p
        s, y = 0, Y
        while y % p == 0:                         # v(Y) = 3s, v(X) = 2s, v(Z) = s + 1
            y //= p
            s += 1
        assert X % p ** (2 * s) == 0 and Y % p ** (3 * s) == 0 and Z % p ** s == 0
        Xq, Yq, Zq = X // p ** (2 * s), Y // p ** (3 * s), Z // p ** s
        M = Xq * Zq % m                          # x/y = p * (unit); Yq is a unit
        assert M % p == 0 and Yq % p
        return (-M // p) * inv(Yq % p, p) % p

    return psi(Qt) * inv(psi(Pt), p) % p


# Supersingular curve  y^2 = x^3 + x  over F_p with p = 3 mod 4 and p + 1 = 4r,
# r prime:
#   #E(F_p) = p + 1 = 4r, and r | p + 1 | p^2 - 1  => embedding degree k = 2.
# F_{p^2} is represented as F_p[i] with i^2 = -1 (irreducible since p = 3 mod 4).
def f2add(x, y, p):
    return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)


def f2sub(x, y, p):
    return ((x[0] - y[0]) % p, (x[1] - y[1]) % p)


def f2mul(x, y, p):
    return ((x[0] * y[0] - x[1] * y[1]) % p, (x[0] * y[1] + x[1] * y[0]) % p)


def f2inv(x, p):
    n = inv((x[0] * x[0] + x[1] * x[1]) % p, p)
    return (x[0] * n % p, (-x[1]) * n % p)


def f2sqrt(rhs, p):
    """Square root in F_p[i], or None if rhs is a non-square there.

    (c + di)^2 = A + Bi  <=>  c^2 - d^2 = A, 2cd = B, (c^2 + d^2)^2 = A^2 + B^2.
    For B != 0, rhs is a square in F_{p^2} exactly when A^2 + B^2 is a square in F_p.
    """
    A, B = rhs
    if B == 0:
        if pow(A, (p - 1) // 2, p) != 1:
            return None
        return (pow(A, (p + 1) // 4, p), 0)
    N = (A * A + B * B) % p
    if pow(N, (p - 1) // 2, p) != 1:
        return None
    s = pow(N, (p + 1) // 4, p)                      # square root of A^2 + B^2
    for ss in (s, p - s):                            # exactly one sign makes both squares
        c2, d2 = (ss + A) * inv(2, p) % p, (ss - A) * inv(2, p) % p
        if pow(c2, (p - 1) // 2, p) != 1:
            continue
        c, d = pow(c2, (p + 1) // 4, p), pow(d2, (p + 1) // 4, p)
        if 2 * c * d % p != B:
            d = p - d
        y = (c, d)
        assert f2mul(y, y, p) == rhs
        return y
    return None


def tangent_slope(P, p):
    """Slope of the tangent at P on y^2 = x^3 + x over F_{p^2}."""
    x1, y1 = P
    x1sq = f2mul(x1, x1, p)
    num = f2add(f2add(x1sq, x1sq, p), f2add(x1sq, (1, 0), p), p)   # 3x^2 + 1
    return f2mul(num, f2inv(f2add(y1, y1, p), p), p)


def eadd(P, Q, p):
    """Point addition on y^2 = x^3 + x over F_{p^2} (None is the identity)."""
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if f2add(y1, y2, p) == (0, 0):
            return None
        lam = tangent_slope(P, p)
    else:
        lam = f2mul(f2sub(y2, y1, p), f2inv(f2sub(x2, x1, p), p), p)
    x3 = f2sub(f2sub(f2mul(lam, lam, p), x1, p), x2, p)
    return (x3, f2sub(f2mul(lam, f2sub(x1, x3, p), p), y1, p))


def emul(k, P, p):
    R = None
    while k:
        if k & 1:
            R = eadd(R, P, p)
        P = eadd(P, P, p)
        k >>= 1
    return R


def line(P, Q, S, p):
    """Line through curve points P and Q (tangent if P == Q), evaluated at S."""
    x1, y1 = P
    x2, y2 = Q
    if P == Q:
        lam = tangent_slope(P, p)
    else:
        lam = f2mul(f2sub(y2, y1, p), f2inv(f2sub(x2, x1, p), p), p)
    return f2sub(f2sub(S[1], y1, p), f2mul(lam, f2sub(S[0], x1, p), p), p)


def miller(A, S, r, p):
    """f_{r,A}(S), where div(f_{r,A}) = r(A) - (rA) - (r-1)(O)."""
    def mulv(U, V):
        return f2mul(U, V, p)

    f, T = (1, 0), A
    for bit in bin(r)[3:]:
        T2 = eadd(T, T, p)                      # f <- f^2 * l_{T,T}(S) / v_{2T}(S)
        f = mulv(mulv(f, f), mulv(line(T, T, S, p), f2inv(f2sub(S[0], T2[0], p), p)))
        T = T2
        if bit == "1":
            T3 = eadd(T, A, p)                  # f <- f * l_{T,A}(S) / v_{T+A}(S)
            if T3 is None:                     # T == -A: only the vertical line is used
                return mulv(f, f2sub(S[0], A[0], p))
            f = mulv(f, mulv(line(T, A, S, p), f2inv(f2sub(S[0], T3[0], p), p)))
            T = T3
    return f


def mov_attack():
    # Need p = 3 mod 4 and p + 1 = 4r with r prime.  (#E(F_p) = p + 1.)
    p = next(q for q in range(10007, 40000)
             if q % 4 == 3 and isprime(q) and isprime((q + 1) // 4))
    r = (p + 1) // 4
    rng = random.Random(7)
    P = None
    for _ in range(10000):                         # a point of order r in E(F_p)
        P = mul(4, random_point(p, 1, 0, rng), p, 1)
        if P is not None:
            break
    else:
        raise RuntimeError("no point of order r found")
    assert mul(r, P, p, 1) is None
    k_secret = 0x5678 % r
    Q = mul(k_secret, P, p, 1)
    P2, Q2 = ((P[0], 0), (P[1], 0)), ((Q[0], 0), (Q[1], 0))   # the same points in F_{p^2}

    # S in E(F_{p^2})[r], off the base field.  #E(F_{p^2}) = (p+1)^2 and the
    # group is (Z/(p+1))^2, so (p+1)/r times any point lands in E[r].
    for _ in range(1000):
        S = None
        for _ in range(300):
            x = (rng.randrange(p), rng.randrange(p))
            y = f2sqrt(f2add(f2mul(f2mul(x, x, p), x, p), x, p), p)
            if y is None or y[1] == 0:
                continue
            cand = emul((p + 1) // r, (x, y), p)
            if cand is not None and cand[0][1] != 0:
                S = cand
                break
        assert S is not None
        try:
            tate = lambda A: pow_op(lambda U, V: f2mul(U, V, p), (1, 0),
                                     miller(A, S, r, p), (p * p - 1) // r)
            g, h = tate(P2), tate(Q2)
        except ValueError:                              # S is in the support of a divisor
            continue
        if g != (1, 0) and pow_op(lambda U, V: f2mul(U, V, p), (1, 0), g, r) == (1, 0):
            break
    else:
        raise RuntimeError("no suitable Tate pairing point found")
    assert tate(emul(2, P2, p)) == pow_op(lambda U, V: f2mul(U, V, p), (1, 0), g, 2), \
        "bilinearity failed"

    # The ECDLP is now a DLP in the multiplicative group of the field F_{p^2}.
    k = bsgs(lambda U, V: f2mul(U, V, p), (1, 0), g, h, r)
    return p, r, k_secret, k


def main():
    ok = []
    (b, N), (b2, N2) = find_curves()
    k1 = 0x1234 % N
    k, largest, work = pohlig_hellman(b, N, k1)
    ok.append(k == k1)
    print("1. POHLIG-HELLMAN   precondition: smooth group order")
    print(f"   y^2 = x^3 + x + {b} over F_{P0};  N = {N}",
          "=", " x ".join(f"{q}^{e}" if e > 1 else str(q) for q, e in sorted(factorint(N).items())))
    print(f"   secret {k1}, recovered {k}: {'RECOVERED' if k == k1 else 'FAILED'};"
          f" work {work} steps (largest prime factor {largest})"
          f" instead of ~{math.isqrt(N)} for a prime-order group of the same size\n")

    G = some_point(P0, A0, b2)
    assert mul(P0, G, P0, A0) is None and G is not None
    k2 = 0x4321 % P0
    k = smart_attack(P0, A0, b2, G, mul(k2, G, P0, A0))
    ok.append(k == k2)
    print("2. SMART / SSSA     precondition: #E(F_p) == p  ('anomalous')")
    print(f"   y^2 = x^3 + x + {b2} over F_{P0};  N = {N2} = p")
    print(f"   secret {k2}, recovered {k}: {'RECOVERED' if k == k2 else 'FAILED'};"
          " cost is two p-adic multiplications by p -- polynomial time\n")

    p, r, k3, k = mov_attack()
    ok.append(k == k3)
    print("3. MOV / FREY-RUECK precondition: small embedding degree")
    print(f"   y^2 = x^3 + x over F_{p};  r = (p+1)/4 = {r};  p^2 = 1 mod r, so k = 2")
    print(f"   secret {k3}, recovered {k}: {'RECOVERED' if k == k3 else 'FAILED'}")
    print("   the pairing moved the problem to F_{p^2}^*, a finite-field DLP, where")
    print("   subexponential index calculus applies -- nothing like it is known for ECDLP")
    if not all(ok):
        raise SystemExit("a structured attack FAILED to recover its discrete log")


if __name__ == "__main__":
    main()
