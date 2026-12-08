#!/usr/bin/env python3
"""Audit the WS3 null model: one timestamp versus many.

The WS3 screen compared P-256 with candidates 1..2000 at one timestamp.  If
the generator could have run at any timestamp, that null is too narrow.  This
pools candidates from nearby timestamps and asks whether P-256's simple
statistics are still ordinary.  It does not test group order, trace,
embedding degree, twist, or a planted CM discriminant (those need point
counting).

Run: python3 -I audit_outlier_null.py
"""
import ctypes
import ctypes.util
import datetime as dt
import hashlib
import statistics

P = 2**256 - 2**224 + 2**192 + 2**96 - 1
B_P256 = 0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B
TIMESTAMP = "1997-08-16 01:52:34"
CANDIDATE = 1842
N_PER_TIMESTAMP = 2000
ALPHA = 0.05
OFFSETS_DAYS = (0, -365, -180, -90, -30, -10, -1, 1, 10, 30, 90, 180, 365)

_libname = ctypes.util.find_library("c") or "libc.so.6"
try:
    libc = ctypes.CDLL(_libname)
except OSError as exc:
    raise SystemExit(f"cannot load libc ({_libname}): {exc}")
libc.srand48.argtypes = [ctypes.c_long]
libc.lrand48.restype = ctypes.c_long

STAT_NAMES = [
    "b_bit_length", "b_bit_count",
    "b_mod_3", "b_mod_5", "b_mod_7", "b_mod_11", "b_mod_13",
    "legendre_b", "j_bit_count", "j_dist_0", "j_dist_1728",
    "seed_bit_count", "c_bit_count",
]
N_TESTS = len(STAT_NAMES)


def popcount(x):
    return bin(x).count("1")


def epoch(ts):
    return int(dt.datetime.strptime(ts, "%Y-%m-%d %H:%M:%S")
               .replace(tzinfo=dt.timezone.utc).timestamp())


def all_seeds(t, n):
    """Sequential pass: candidates 1..n, one 20-byte seed each."""
    libc.srand48(t)
    for cand in range(1, n + 1):
        yield cand, bytes((libc.lrand48() >> 23) & 0xFF for _ in range(20))


def derive_c(seed):
    z = int.from_bytes(seed, "big")
    v = (P.bit_length() - 1) // 160
    w = P.bit_length() - 160 * v - 1
    c = int.from_bytes(hashlib.sha1(seed).digest(), "big") & ((1 << w) - 1)
    for i in range(1, v + 1):
        c = (c << 160) | int.from_bytes(
            hashlib.sha1(((z + i) % (1 << 160)).to_bytes(20, "big")).digest(), "big")
    return c


def derive_b(c):
    rhs = (-27 * pow(c, -1, P)) % P
    if pow(rhs, (P - 1) // 2, P) != 1:
        return None
    b = pow(rhs, (P + 1) // 4, P)
    assert b * b % P == rhs
    return b


def j_invariant(b):
    a = P - 3
    a3 = pow(a, 3, P)
    num = (1728 * 4 * a3) % P
    den = (4 * a3 + 27 * pow(b, 2, P)) % P
    return 0 if den == 0 else num * pow(den, -1, P) % P


def stats(seed, b, c):
    j = j_invariant(b)
    leg = pow(b, (P - 1) // 2, P)
    return {
        "b_bit_length": b.bit_length(),
        "b_bit_count": popcount(b),
        "b_mod_3": b % 3,
        "b_mod_5": b % 5,
        "b_mod_7": b % 7,
        "b_mod_11": b % 11,
        "b_mod_13": b % 13,
        "legendre_b": 1 if leg == 1 else -1,
        "j_bit_count": popcount(j),
        "j_dist_0": min(j, P - j),
        "j_dist_1728": min((j - 1728) % P, (1728 - j) % P),
        "seed_bit_count": popcount(int.from_bytes(seed, "big")),
        "c_bit_count": popcount(c),
    }


def empirical_p(x, values):
    n = len(values)
    le = sum(1 for v in values if v <= x)
    ge = sum(1 for v in values if v >= x)
    return min(1.0, 2.0 * min(le, ge) / n)


def main():
    t0 = epoch(TIMESTAMP)
    timestamps = [t0 + d * 86400 for d in OFFSETS_DAYS]
    pooled = {name: [] for name in STAT_NAMES}
    point = None
    valid = 0

    for t in timestamps:
        for cand, seed in all_seeds(t, N_PER_TIMESTAMP):
            c = derive_c(seed)
            b = derive_b(c)
            if b is None:
                continue
            if t == t0 and cand == CANDIDATE:
                assert b == B_P256, "derived b does not match the published P-256 b"
                point = stats(seed, b, c)
                continue
            valid += 1
            s = stats(seed, b, c)
            for name in STAT_NAMES:
                pooled[name].append(s[name])

    assert point is not None
    print(f"pooled null: {valid} valid sibling curves from {len(timestamps)} timestamps")
    print(f"P-256 timestamp: {TIMESTAMP} UTC; candidate {CANDIDATE}\n")
    print(f"{'statistic':16} {'P-256':>22} {'null mean':>22} {'null sd':>12} "
          f"{'z':>8} {'p':>8} {'p_bonf':>8}  flag")
    flags = 0
    for name in STAT_NAMES:
        vals = pooled[name]
        x = point[name]
        mean = statistics.fmean(vals)
        sd = statistics.pstdev(vals)
        z = (x - mean) / sd if sd else 0.0
        z_s = f"{z:8.3f}" if sd else "     n/a"
        p = empirical_p(x, vals)
        p_bonf = min(1.0, p * N_TESTS)
        flag = p_bonf < ALPHA
        flags += flag
        print(f"{name:16} {x:>22} {mean:>22.6g} {sd:>12.6g} "
              f"{z_s} {p:>8.4f} {p_bonf:>8.4f}  {'FLAG' if flag else ''}")
    print(f"\nflags after Bonferroni (m={N_TESTS}): {flags}")
    if flags:
        print("At least one simple statistic flags P-256; a focused look is warranted.")
    else:
        print("No simple b/j/seed statistic distinguishes P-256 from this broader")
        print("null; order-based properties are not tested here.")


if __name__ == "__main__":
    main()
