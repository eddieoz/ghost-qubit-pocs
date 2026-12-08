#!/usr/bin/env python3
"""G-14: does a real library reject an off-curve P-256 point?

The toy invalid-curve attack assumes the peer does not validate points.  This
checks that assumption against the `cryptography` package (OpenSSL decode):
a valid generator is accepted; an off-curve point (y+1) and a coordinate >= p
are rejected.  One widely deployed stack, not every library or API.

Run: python3 -I audit_point_validation.py   (needs `cryptography`)
"""
from cryptography.hazmat.primitives.asymmetric import ec

P = 2**256 - 2**224 + 2**192 + 2**96 - 1
GX = 0x6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296
GY = 0x4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5
CURVE = ec.SECP256R1()


def encoded(x, y):
    return b"\x04" + x.to_bytes(32, "big") + y.to_bytes(32, "big")


def try_load(label, point):
    try:
        ec.EllipticCurvePublicKey.from_encoded_point(CURVE, point)
        print(f"{label:34} ACCEPTED")
        return True
    except ValueError as exc:
        print(f"{label:34} REJECTED ({type(exc).__name__})")
        return False


def main():
    print("=== P-256 point validation in cryptography/OpenSSL ===")
    ok_valid = try_load("valid generator", encoded(GX, GY))
    ok_off = try_load("off-curve (generator y+1)", encoded(GX, GY + 1))
    ok_big = try_load("coordinate >= p", encoded(GX, P + 1))
    verdict = ok_valid and not ok_off and not ok_big
    print("\nResult:", "PASS - this stack validates points on decode"
          if verdict else "FAIL - point validation did not behave as expected")
    print("The invalid-curve attack needs an implementation that skips validation;")
    print("it is a mechanism, not a default property of P-256.")
    if not verdict:
        raise SystemExit("point-validation audit FAILED")


if __name__ == "__main__":
    main()
