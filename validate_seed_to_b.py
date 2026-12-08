#!/usr/bin/env python3
"""Verify c*b^2 = -27 (mod p), with c derived from the published seed.

Procedure (ANSI X9.62 A.3.3.2 / FIPS 186-4 D.5 / NIST SP 800-186 C.3):
l = p.bit_length(), v = (l-1)//160, w = l-160*v-1;
h0 = low w bits of SHA-1(seed); h_i = SHA-1((seed+i) mod 2^160);
c = h0||...||hv; with a=-3, b^2*c = -27 (mod p).
p, a, b and seed are read from the installed OpenSSL, not transcribed.

Run: python3 -I validate_seed_to_b.py
"""
import hashlib
import os
import re
import subprocess

OPENSSL_BIN = os.environ.get("OPENSSL_BIN", "openssl")
HEX_LINE = re.compile(r"^\s*((?:[0-9a-f]{2}:?)+)\s*$")


def openssl_params(name):
    text = subprocess.run([OPENSSL_BIN, "ecparam", "-name", name, "-param_enc",
                           "explicit", "-text", "-noout"],
                          capture_output=True, text=True, check=True).stdout
    lines = text.splitlines()

    def value_after(label):
        try:
            start = next(i for i, line in enumerate(lines) if line.startswith(label))
        except StopIteration:
            raise SystemExit(f"openssl ecparam output lacks {label!r}; "
                             "this parser targets OpenSSL 1.1.1 text output")
        inline = lines[start][len(label):].strip()
        if inline:
            return inline.split()[0].replace(":", "")
        out = ""
        for line in lines[start + 1:]:
            m = HEX_LINE.match(line)
            if not m:
                break
            out += m.group(1).replace(":", "")
        return out

    return dict(p=int(value_after("Prime:"), 16), a=int(value_after("A:"), 16),
                b=int(value_after("B:"), 16), seed=value_after("Seed:"))


def derive_c(seed_hex, p):
    seed = bytes.fromhex(seed_hex)
    z = int.from_bytes(seed, "big")
    v = (p.bit_length() - 1) // 160
    w = p.bit_length() - 160 * v - 1
    c = int.from_bytes(hashlib.sha1(seed).digest(), "big") & ((1 << w) - 1)
    for i in range(1, v + 1):
        c = (c << 160) | int.from_bytes(
            hashlib.sha1(((z + i) % (1 << 160)).to_bytes(20, "big")).digest(), "big")
    return c


def main():
    print(f"{'curve':6} {'bits of c':>10} {'a == -3':>8} {'c*b^2 == -27 (mod p)':>24}")
    results = []
    for label, ov in (("P-256", "prime256v1"), ("P-384", "secp384r1"),
                      ("P-521", "secp521r1")):
        q = openssl_params(ov)
        c = derive_c(q["seed"], q["p"])
        a_ok = q["a"] == q["p"] - 3
        b_ok = c * q["b"] * q["b"] % q["p"] == (-27) % q["p"]
        results.append(a_ok and b_ok)
        print(f"{label:6} {c.bit_length():>10} {str(a_ok):>8} {str(b_ok):>24}")
    passed = sum(results)
    print(f"\n{passed}/{len(results)} curves: seed-derived c and a=-3 satisfy c*b^2=-27.")
    if passed != len(results):
        raise SystemExit("derivation check FAILED")


if __name__ == "__main__":
    main()
