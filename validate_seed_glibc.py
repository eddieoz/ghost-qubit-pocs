#!/usr/bin/env python3
"""Verify that the NIST prime-curve seeds are glibc lrand48() >> 23 output.

Model: srand48(t); discard (candidate-1)*20 outputs; the next 20 outputs of
lrand48() >> 23 are the 160-bit seed.  Timestamp and candidate index come from
Anthropic's published table; glibc is called via ctypes, not reimplemented.

Run: python3 -I validate_seed_glibc.py
"""
import ctypes
import ctypes.util
import datetime as dt

_libname = ctypes.util.find_library("c") or "libc.so.6"
try:
    libc = ctypes.CDLL(_libname)
except OSError as exc:
    raise SystemExit(f"cannot load libc ({_libname}): {exc}")
libc.srand48.argtypes = [ctypes.c_long]
libc.lrand48.restype = ctypes.c_long

# Published seeds: FIPS 186-4 (P-192..P-521) and ANSI X9.62 (prime192v*).
# Timestamp and candidate index are from Anthropic's table.
CASES = [
    ("P-192",     "1997-05-18 14:45:34",  139, "3045AE6FC8422F64ED579528D38120EAE12196D5"),
    ("P-521",     "1997-08-08 01:12:04", 1136, "D09E8800291CB85396CC6717393284AAA0DA64BA"),
    ("P-256",     "1997-08-16 01:52:34", 1842, "C49D360886E704936A6678E1139D26B7819F7E90"),
    ("P-384",     "1997-08-30 14:50:08", 2688, "A335926AA319A27A1D00896A6773A4827ACDAC73"),
    ("P-224",     "1998-04-03 12:52:07", 7026, "BD71344799D5C7FCDC45B59FA3B9AB8F6A948BC5"),
    ("prime192v3","1997-05-18 14:45:34", 5228, "C469684435DEB378C4B65CA9591E2A5763059A2E"),
]


def regenerate(ts, candidate):
    """Return the 20 bytes the model predicts for this timestamp/candidate."""
    t = int(dt.datetime.strptime(ts, "%Y-%m-%d %H:%M:%S")
            .replace(tzinfo=dt.timezone.utc).timestamp())
    libc.srand48(t)
    for _ in range((candidate - 1) * 20):
        libc.lrand48()
    return bytes((libc.lrand48() >> 23) & 0xFF for _ in range(20)), t


def main():
    print(f"{'curve':11} {'UTC timestamp':20} {'epoch':>10} {'cand':>5}  result")
    ok = 0
    for name, ts, cand, want in CASES:
        got, t = regenerate(ts, cand)
        match = got.hex().upper() == want
        ok += match
        print(f"{name:11} {ts:20} {t:10d} {cand:5d}  "
              f"{'MATCH' if match else 'MISMATCH'}  {got.hex().upper()}")
    print(f"\n{ok}/{len(CASES)} seeds reproduced from timestamp + index alone "
          f"using the system glibc (no brute force, no known seed bytes as input).")

    p256 = next(c for c in CASES if c[0] == "P-256")
    got, _ = regenerate(p256[1], p256[2] + 1)
    control_ok = got.hex().upper() != p256[3]
    print("control (P-256 timestamp, candidate 1843 instead of 1842):",
          "no match (as expected)" if control_ok else "MATCH (model is not discriminating)")
    first = (p256[2] - 1) * 20
    print(f"per run: 20 lrand48 outputs per candidate; "
          f"P-256 seed is outputs {first}..{first + 19} (0-based)")
    if ok != len(CASES) or not control_ok:
        raise SystemExit("seed regeneration check FAILED")


if __name__ == "__main__":
    main()
