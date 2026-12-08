# PoCs — "O Qubit Fantasma — Parte 2: A Rachadura na Garantia, Não na Fechadura"

Reproduction package for the proof-of-concepts cited in the article
(*O Qubit Fantasma — Parte 2 — A Rachadura na Garantia, Não na Fechadura*).
Each script answers one question the article makes a claim about, verifies its
own result, and exits non-zero on failure. Nothing here attacks a deployed key:
`ecdsa_nonce_p256.py` and `ecdsa_nonce_p521.py` are the only scripts touching
real curves, and each does so against a key it generates itself. Everything
else runs on toy curves or public constants.

All 14 scripts were statically reviewed and executed on 2026-12-08 (Ubuntu,
Python 3.9.13, sympy 1.13.3, cryptography 44.0.3, OpenSSL 1.1.1q, with
`cypari2` installed for the point-count audit): every run exited 0 and every
article claim was confirmed against actual output. `ecdsa_nonce_p521.py` was
added the same day and runs in a dedicated venv with `fpylll` 0.6.4. It was
code-reviewed and trimmed for publication the same day (docstring and comments
only; behavior unchanged) and re-executed with exit 0 — full case and
`--sweep` (threshold: 60/64/68/72 fail, 76/80 recover). Its claim-validation
report lives in `qc-research/2026-12-08-p521-nonce-bias-claim.md` (not bundled
here).

## Requirements

- Python 3.9+ with `sympy` and `cryptography` (see `requirements.txt`)
- `openssl` CLI on PATH (see platform notes below)
- `cypari2` (PARI/GP) only for `audit_point_count.py`; without it the script
  exits gracefully with code 2 (SKIP)
- `fpylll` (with `cysignals`) only for `ecdsa_nonce_p521.py`; install it in a
  dedicated venv (see below) — unlike `cypari2`, the script has no graceful
  SKIP without it (it fails at import: a missing dependency, not a failure)
- `gcc` with pthreads for `rho_bench.c`

```sh
pip install -r requirements.txt
```

## Platform notes and limitations

These scripts were developed and verified on Linux (Ubuntu, glibc, OpenSSL
1.1.1q). They are honest reproductions of specific mechanisms, not portable
test suites:

- **`validate_seed_glibc.py`, `audit_outlier_null.py`** load the system glibc
  via `ctypes` (`srand48`/`lrand48`). They are Linux/glibc-specific; on macOS
  or musl they will not find the same library. This is the point — the claim
  is about the *system's own* generator, not a reimplementation.
- **`validate_seed_to_b.py`, `validate_structure.py`, `audit_point_count.py`**
  parse `openssl ecparam` output and were verified against OpenSSL 1.1.1
  formats. On other OpenSSL versions the parser raises an explicit error
  rather than guessing. Set `OPENSSL_BIN=/path/to/openssl` to point at a
  specific binary.
- **`audit_point_count.py`** additionally needs `cypari2` (PARI/GP bindings);
  it exits with code 2 (SKIP) when absent, by design.
- **`rho_bench.c`** needs a manual build (`gcc -O2 ... -lpthread -lm`) and is
  multithreaded; results depend on thread scheduling and machine load.
- **`ecdsa_nonce_p521.py`** needs `fpylll` (compiled lattice reduction;
  install `fpylll` + `cysignals` in its own venv). It is the P-521 analogue
  of `ecdsa_nonce_p256.py`: real curve, self-generated key, lab-only. It
  models the CVE-2024-31497 nonce bias (a 512-bit hash output for a 521-bit
  order), which matters for the P-521 ECC leaves in the proposed Bitcoin
  upgrade.

## Recorded numbers vs. your machine

The article quotes figures from recorded runs (2026-12-06): e.g. the rho
benchmark's "167.8 s / 2^30.96 additions / 1.244×10⁷ adds/s" and the LLL
reduction's "~2.8 s". **Your run will produce different numbers.** Pollard rho
is probabilistic and LLL/rho timings depend on machine and load — the
2026-12-08 code review (per `REVIEW-REPORT.md`, not bundled here) re-ran both
and measured 234.9 s and 5.9 s respectively, still confirming every mechanism
and verdict. What the scripts verify is the mechanism and the verdicts (key
recovered, rejections confirmed, flags counted); the specific timings and
throughput lines are machine-specific, as the article's appendix states. Do not
treat timing differences as discrepancies with the article.

Note on exit codes: `audit_point_count.py` exits **2** (not an error) when
`cypari2` is absent — a deliberate SKIP, reported as such in its output. Every
other script exits 0 on success and non-zero only on a genuine verification
failure.

## Running

Every Python script runs standalone, with no arguments:

```sh
python3 validate_seed_glibc.py
```

The C benchmark:

```sh
gcc -O2 -o rho_bench rho_bench.c -lpthread -lm
./rho_bench
```

The P-521 nonce-bias PoC (needs `fpylll`; keep it in its own venv):

```sh
python3 -m venv /tmp/qc-p521-venv
/tmp/qc-p521-venv/bin/pip install fpylll cysignals
/tmp/qc-p521-venv/bin/python -I ecdsa_nonce_p521.py          # full case, ~25 s
/tmp/qc-p521-venv/bin/python -I ecdsa_nonce_p521.py --sweep  # threshold sweep
```

## First run (quick start)

A fast verification pass, in this order (~10 s total):

```sh
python3 -I validate_seed_glibc.py     # ~1 s — ends "6/6 seeds reproduced ..."
python3 -I validate_seed_to_b.py      # ~1 s — ends "3/3 curves: ... c*b²=−27"
python3 -I audit_point_validation.py  # <1 s — ends "Result: PASS"
python3 -I toy_invalid_curve.py       # ~1 s — ends "recovered d = ... -> RECOVERED"
```

**How to tell success from failure:** exit code 0 plus a final verdict line
(`MATCH`, `RECOVERED`, `PASS`, `OK`) means the script verified its claim.
A non-zero exit is a genuine failure — every script asserts its own result.
One exception: `audit_point_count.py` exits **2** as a deliberate SKIP when
`cypari2` is absent (it prints `SKIP: cypari2/PARI not installed`); that is
not an error.

Longer runs (ballpark, machine-dependent): `toy_index_calculus.py` ~1 s;
`ecdsa_nonce_p256.py` a few seconds (LLL reduction ~3–10 s);
`ecdsa_nonce_p521.py` ~25 s (full case; LLL reduction ~4–9 s);
`audit_nonce_threshold.py` under ~2 min; `rho_bench` ~3–4 min — it is
multithreaded and prints nothing until the end, which is normal, not hung.

Timing lines vary by machine and load; the mechanisms and verdicts are what
the scripts verify. `rho_bench` is probabilistic (Pollard rho) — its recorded
figures in the article are machine-specific, as stated in the article's
appendix.

## What each script verifies

| Script | Question | Result verified against the article |
|---|---|---|
| `validate_seed_glibc.py` | Are the NIST curve seeds `lrand48` output from a timestamp? | 6/6 seeds reproduced from `srand48(871696354)` (P-256, 1997-08-16 01:52:34 UTC), with a control candidate that correctly does not match |
| `validate_seed_to_b.py` | Does the seed determine the curve coefficient `b`? | `c·b² ≡ −27 (mod p)` for P-256, P-384, P-521, parameters read from the installed OpenSSL |
| `validate_structure.py` | Do the curves satisfy any precondition of a known attack beating √n? | None for P-256, P-384, P-521, secp256k1, Curve25519 (prime order, not anomalous, embedding > 10⁶, no small CM) |
| `toy_structured_attacks.py` | What does a structural weakness buy an attacker? | Pohlig–Hellman, Smart/SSSA and MOV/Frey–Rück each recover the discrete log on toy curves that have the matching precondition |
| `toy_index_calculus.py` | Does the published subexponential chain work? | 1,033-point curve: coverage 0.622, 641 relations, secret xi = 1017 recovered; the galactic contraction step is honestly replaced by brute force |
| `toy_invalid_curve.py` | What if a peer does not validate points? | Six unvalidated queries with small-order points recover the key via CRT (mechanism demo, toy curve) |
| `ecdsa_nonce_p256.py` | Where is ECDSA itself fragile? | On a self-generated real P-256 key: nonce reuse recovers the key; 18 signatures with 40 known zero nonce bits recover it via LLL |
| `ecdsa_nonce_p521.py` | What does the CVE-2024-31497 P-521 nonce bias mean for the proposed Bitcoin upgrade? | On a self-generated real P-521 key: 80 SHA-512-width nonces (top 9 bits zero, bit lengths 505–512) recover the key via LLL (~8 s) and a forged signature verifies under the true public key; the SHAKE256 + rejection-sampling control is not recovered; plain-LLL threshold is 76 signatures (60–72 fail; information bound 58; the published ~60 uses stronger reduction). Conditional: needs `fpylll` |
| `attack_chain_oracle.py` | What would a discrete-log break allow? | CA-key forgery and recorded-session decryption succeed given a DLP oracle; a hybrid ECDH+KEM exchange rejects decryption when only the ECDH half is broken. Contingency model, not a claim that P-256 is broken |
| `audit_point_validation.py` | Does a real library reject an off-curve point? | `cryptography`/OpenSSL reject off-curve points and coordinates ≥ p (one stack, not every library) |
| `audit_nonce_threshold.py` | Where does the biased-nonce lattice attack start to work? | 18 signatures succeed from ~28 known low nonce bits; 14 signatures suffice with 40 bits |
| `audit_outlier_null.py` | Is P-256's generation statistically unusual across timestamps? | 12,881 sibling curves from 13 timestamps: 0/13 flags after Bonferroni |
| `audit_point_count.py` | Is P-256 an order-based outlier? | 121 valid siblings: 0/11 flags after Bonferroni; no small CM for P-256; candidate 876 has prime order with composite twist. Requires `cypari2` |
| `rho_bench.c` | How fast is a real generic attack here? | Solves a 62-bit DLP with Pollard rho (distinguished points, negation map, 20 threads); figures are machine-specific |

## Ethics and scope

- No deployed key, wallet, or certificate is touched.
- Each script states in its docstring what it does and does not prove.
- `attack_chain_oracle.py` and the toy attacks demonstrate mechanisms under
  explicitly labeled preconditions; they are not claims that any deployed
  system is broken.
- `ecdsa_nonce_p521.py` models a specification hazard (a 512-bit nonce
  derivation for P-521, the CVE-2024-31497 bias) relevant to the P-521 ECC
  leaves in the proposed Bitcoin upgrade; it tests no actual BIP
  implementation, wallet, exchange, or deployed key.
- The article's conclusion is unchanged by anything here: the publicly
  demonstrated weaknesses are scheme-level (ECDSA nonces, missing point
  validation), not a practical break of 256-bit ECC.