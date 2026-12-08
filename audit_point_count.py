#!/usr/bin/env python3
"""Order-based outlier screen and candidate-876 point count (G-09/G-10).

Adds to the simple b/j/seed screens the invariants that require point
counting: group order/trace, order/twist residues, an embedding-degree lower
bound, and a small-CM-discriminant check.  It point-counts up to 130 seed-
derived sibling curves (13 timestamps x 10 valid curves among candidates
1..20), compares P-256 against them, then point-counts candidate 876.  The
statistics, sample and decision rule were frozen in
tasks/point-count-preregistration.md before this run.

Requires cypari2 (PARI/GP).  Run with a Python that has it, e.g.
    python -I poc/audit_point_count.py
Without cypari2 the script prints the limitation and exits 2.  No deployed
key or system is touched.

Run: python3 -I audit_point_count.py
"""
import ctypes
import ctypes.util
import datetime as dt
import hashlib
import os
import re
import statistics
import subprocess
import sys

try:
    import cypari2
except ImportError:
    print("SKIP: cypari2/PARI not installed; point counting unavailable.")
    print("Install with: pip install --only-binary=:all: cypari2")
    sys.exit(2)

P = 2**256 - 2**224 + 2**192 + 2**96 - 1
TIMESTAMP = "1997-08-16 01:52:34"
CANDIDATE_FLAGGED = 876
N_TESTS = 11
ALPHA = 0.05
CM_LIMIT = 10**6
EMBED_CAP = 1000
OFFSETS_DAYS = (0, -365, -180, -90, -30, -10, -1, 1, 10, 30, 90, 180, 365)
PER_TIMESTAMP = 10
MAX_CANDIDATE = 20
HEX_LINE = re.compile(r"^\s*((?:[0-9a-f]{2}:?)+)\s*$")

_libname = ctypes.util.find_library("c") or "libc.so.6"
try:
    libc = ctypes.CDLL(_libname)
except OSError as exc:
    raise SystemExit(f"cannot load libc ({_libname}): {exc}")
libc.srand48.argtypes = [ctypes.c_long]
libc.lrand48.restype = ctypes.c_long

pari = cypari2.Pari()
pari.allocatemem(1024 * 1024 * 1024, silent=True)

STAT_NAMES = [
    "order_bits", "trace", "trace_parity",
    "order_mod_3", "order_mod_5", "order_mod_7", "order_mod_11", "order_mod_13",
    "twist_mod_3", "twist_mod_5", "embedding_degree_cap",
]
OPENSSL_BIN = os.environ.get("OPENSSL_BIN", "openssl")


def epoch(ts):
    return int(dt.datetime.strptime(ts, "%Y-%m-%d %H:%M:%S")
               .replace(tzinfo=dt.timezone.utc).timestamp())


def seed_for_candidate(t, candidate):
    libc.srand48(t)
    for _ in range((candidate - 1) * 20):
        libc.lrand48()
    return bytes((libc.lrand48() >> 23) & 0xFF for _ in range(20))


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
    return pow(rhs, (P + 1) // 4, P)


def point_count(p, b):
    E = pari.ellinit([0, 0, 0, -3, pari(b)], pari(p))
    return int(pari.ellcard(E))


def cm_small(p, n, limit=CM_LIMIT):
    """Return (small_disc, |D|), where D is the squarefree part of 4p-t^2."""
    t = p + 1 - n
    N = 4 * p - t * t
    if N == 0:
        return True, 0
    f = pari.factor(pari(N), limit)
    D = 1
    remainder = N
    for i in range(f.nrows()):
        prime = int(f[i, 0])
        exponent = int(f[i, 1])
        remainder //= prime ** exponent
        if exponent % 2:
            D *= prime
    if remainder > 1 and not int(pari.issquare(pari(remainder))):
        D *= remainder
    return abs(D) < limit, abs(D)


def embedding_degree(p, n, cap=EMBED_CAP):
    for k in range(1, cap + 1):
        if pow(p, k, n) == 1:
            return k
    return cap + 1


def curve_stats(p, n):
    t = p + 1 - n
    small, D = cm_small(p, n)
    return {
        "order_bits": n.bit_length(),
        "trace": t,
        "trace_parity": t & 1,
        "order_mod_3": n % 3,
        "order_mod_5": n % 5,
        "order_mod_7": n % 7,
        "order_mod_11": n % 11,
        "order_mod_13": n % 13,
        "twist_mod_3": (p + 1 + t) % 3,
        "twist_mod_5": (p + 1 + t) % 5,
        "embedding_degree_cap": embedding_degree(p, n),
        "cm_D": D,
        "cm_small": small,
        "order": n,
    }


def openssl_params(name):
    text = subprocess.run(
        [OPENSSL_BIN, "ecparam", "-name", name, "-param_enc", "explicit",
         "-text", "-noout"], capture_output=True, text=True, check=True).stdout
    lines = text.splitlines()

    def collect(label):
        try:
            start = next(i for i, line in enumerate(lines) if line.startswith(label))
        except StopIteration:
            raise SystemExit(f"openssl ecparam output lacks {label!r}; "
                             f"this parser targets OpenSSL 1.1.1 text output")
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

    return {"p": int(collect("Prime:"), 16), "a": int(collect("A:"), 16),
            "b": int(collect("B:"), 16), "n": int(collect("Order:"), 16)}


def empirical_p(x, values):
    n = len(values)
    le = sum(1 for v in values if v <= x)
    ge = sum(1 for v in values if v >= x)
    return min(1.0, 2.0 * min(le, ge) / n)


def main():
    print("=== 0. environment ===")
    version = subprocess.run([OPENSSL_BIN, "version"], capture_output=True,
                             text=True, check=True).stdout.strip()
    print(f"OpenSSL binary: {OPENSSL_BIN} ({version})")
    print("PARI via cypari2; allocated 1 GiB stack")
    print("pre-registration: tasks/point-count-preregistration.md")
    print(f"sample: {len(OFFSETS_DAYS)} timestamps x first {PER_TIMESTAMP} valid "
          f"curves among candidates 1..{MAX_CANDIDATE}\n")

    print(f"=== 1. deployed curves (order from {OPENSSL_BIN}) ===")
    deployed = {}
    for name in ("prime256v1", "secp384r1", "secp521r1", "secp256k1"):
        q = openssl_params(name)
        s = curve_stats(q["p"], q["n"])
        deployed[name] = s
        print(f"{name:12} p={q['p'].bit_length():3d} bits  order={s['order_bits']:3d} bits  "
              f"trace={s['trace']}  emb>={s['embedding_degree_cap']}  "
              f"|D|={s['cm_D']}  cm_small={s['cm_small']}")
    print(f"emb>={EMBED_CAP + 1} means no k <= {EMBED_CAP} with p^k == 1 mod n "
          "(a lower bound, not a measured degree).")

    print("\n=== 2. PARI sanity check on P-256 ===")
    documented = deployed["prime256v1"]["order"]
    counted = point_count(P, openssl_params("prime256v1")["b"])
    print(f"OpenSSL order : {documented}")
    print(f"PARI ellcard  : {counted}")
    print(f"match         : {documented == counted}\n")
    if documented != counted:
        raise SystemExit("PARI sanity check FAILED")

    print("=== 3. sibling point-count null ===")
    t0 = epoch(TIMESTAMP)
    timestamps = [t0 + d * 86400 for d in OFFSETS_DAYS]
    pooled = {name: [] for name in STAT_NAMES}
    valid = 0
    for ti, t in enumerate(timestamps):
        taken = 0
        for cand in range(1, MAX_CANDIDATE + 1):
            if taken >= PER_TIMESTAMP:
                break
            b = derive_b(derive_c(seed_for_candidate(t, cand)))
            if b is None:
                continue
            n = point_count(P, b)
            s = curve_stats(P, n)
            for name in STAT_NAMES:
                pooled[name].append(s[name])
            valid += 1
            taken += 1
        print(f"  timestamp {ti + 1:2d}/{len(timestamps)}: {taken} curves "
              f"(total {valid})", flush=True)

    print(f"\nvalid sibling curves: {valid}")
    target = deployed["prime256v1"]
    print(f"{'statistic':22} {'P-256':>24} {'null mean':>24} {'null sd':>12} "
          f"{'z':>8} {'p':>8} {'p_bonf':>8}  flag")
    flags = 0
    degenerate = 0
    for name in STAT_NAMES:
        vals = pooled[name]
        x = target[name]
        mean = statistics.fmean(vals)
        sd = statistics.pstdev(vals)
        z = (x - mean) / sd if sd else 0.0
        z_s = f"{z:8.3f}" if sd else "     n/a"
        degenerate += sd == 0
        p = empirical_p(x, vals)
        p_bonf = min(1.0, p * N_TESTS)
        flag = p_bonf < ALPHA
        flags += flag
        print(f"{name:22} {x:>24} {mean:>24.6g} {sd:>12.6g} "
              f"{z_s} {p:>8.4f} {p_bonf:>8.4f}  {'FLAG' if flag else ''}")
    print(f"\nflags after Bonferroni (m={N_TESTS}): {flags} "
          f"({degenerate} zero-variance statistics cannot be tested)")
    print(f"P-256 small CM discriminant: {target['cm_small']} (|D|={target['cm_D']})")
    if flags:
        print("At least one order-based statistic flags P-256; a focused look")
        print("is warranted.  This does not prove the absence of every trapdoor.\n")
    else:
        print("No flag means these order-based statistics do not distinguish")
        print("P-256 from the sibling sample; it closes the specific")
        print("no-point-counting gap, not every possible trapdoor.\n")

    print("=== 4. candidate 876 ===")
    b876 = derive_b(derive_c(seed_for_candidate(t0, CANDIDATE_FLAGGED)))
    if b876 is None:
        print("candidate 876 has no quadratic-residue b")
        sys.exit(1)
    n876 = point_count(P, b876)
    s876 = curve_stats(P, n876)
    t876 = P + 1 - n876
    twist = P + 1 + t876
    order_prime = int(pari.isprime(pari(n876)))
    twist_prime = int(pari.isprime(pari(twist)))
    print(f"order       : {n876}")
    print(f"order bits  : {s876['order_bits']}")
    print(f"order prime : {order_prime}")
    print(f"trace       : {t876}")
    print(f"twist order : {twist}")
    print(f"twist prime : {twist_prime}")
    print(f"embedding   : >={s876['embedding_degree_cap']}")
    print(f"|CM D|      : {s876['cm_D']}  (cm_small={s876['cm_small']})")
    print(f"order mod 3/5/7/11/13: "
          f"{s876['order_mod_3']}/{s876['order_mod_5']}/{s876['order_mod_7']}/"
          f"{s876['order_mod_11']}/{s876['order_mod_13']}")
    print(f"\nComputed verdict: order prime={order_prime == 1}, "
          f"twist prime={twist_prime == 1}, emb>={EMBED_CAP + 1}="
          f"{s876['embedding_degree_cap'] > EMBED_CAP}, small CM={s876['cm_small']}")
    if order_prime and not twist_prime:
        print("Candidate 876 is prime-order but twist-composite: not a visible")
        print("prime-order-plus-prime-twist trapdoor.")
    elif order_prime and twist_prime:
        print("Candidate 876 has prime order and prime twist.")
    else:
        print("Candidate 876 does not have prime order.")


if __name__ == "__main__":
    main()
