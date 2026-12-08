/* rho_bench.c -- a real generic ECDLP attack, run to measure throughput.
 *
 * Toy curve: y^2 = x^3 + x over F_p with p = 2^64 - c, p = 3 mod 4.  For such p
 * the curve is supersingular with #E(F_p) = p + 1 = 4r, r prime, so the group
 * order is known without point counting.  The DLP is taken in the order-r
 * subgroup.
 *
 * Algorithm: Pollard rho, r-adding walk, distinguished points, shared table,
 * negation map (a point is identified with its negative; key = x only).
 *
 * This is NOT a break of anything deployed.  It establishes how many group
 * additions per second one laptop can do, and what that implies when scaled.
 *
 * Build: gcc -O3 -march=native -pthread -o rho_bench rho_bench.c -lm
 * Run:   ./rho_bench [threads]        (default threads = 20)
 */
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

typedef unsigned __int128 u128;

static uint64_t P, C, R;                    /* field prime, p = 2^64 - C, order r */
static uint64_t GX, GY, QX, QY;

#define NADD 32
#define DBITS 18
#define TBL_BITS 20
#define TBL_SIZE (1u << TBL_BITS)

typedef struct { uint64_t x, a, b; int used; } Ent;
static Ent tbl[TBL_SIZE];
static uint64_t mc[NADD], md[NADD], mx[NADD], my[NADD];   /* jumps c_j G + d_j Q */
static atomic_int found;
static atomic_ullong total_steps;
static uint64_t answer;
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;

static inline uint64_t gmul(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)((u128)a * b % m);
}
static inline uint64_t mulmod(uint64_t a, uint64_t b) {   /* fast: modulus P = 2^64 - C */
    u128 t = (u128)a * b;
    uint64_t lo = (uint64_t)t, hi = (uint64_t)(t >> 64);
    u128 acc = (u128)hi * C + lo;                         /* 2^64 = C (mod P) */
    while (acc >> 64) {                                    /* fold the carry back in */
        acc = (uint64_t)acc + (u128)(uint64_t)(acc >> 64) * C;
    }
    uint64_t v = (uint64_t)acc;
    while (v >= P) v -= P;
    return v;
}
static inline uint64_t addp(uint64_t a, uint64_t b) { uint64_t s = a + b; if (s >= P || s < a) s -= P; return s; }
static inline uint64_t subp(uint64_t a, uint64_t b) { return a >= b ? a - b : P - b + a; }
static inline uint64_t addr(uint64_t a, uint64_t b) { uint64_t s = a + b; return s >= R || s < a ? s - R : s; }

static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1; a %= m;
    while (e) { if (e & 1) r = gmul(r, a, m); a = gmul(a, a, m); e >>= 1; }
    return r;
}
static inline uint64_t invp(uint64_t a) { return powmod(a, P - 2, P); }

static int is_prime(uint64_t n) {
    static const uint64_t bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    if (n < 2) return 0;
    uint64_t d = n - 1; int s = 0;
    while (!(d & 1)) { d >>= 1; s++; }
    for (size_t i = 0; i < sizeof bases / sizeof *bases; i++) {
        uint64_t a = bases[i] % n; if (!a) continue;
        uint64_t x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (int j = 1; j < s; j++) { x = gmul(x, x, n); if (x == n - 1) { ok = 1; break; } }
        if (!ok) return 0;
    }
    return 1;
}

typedef struct { uint64_t x, y; int inf; } Pt;

static void padd(Pt *o, const Pt *A, const Pt *B) {
    if (A->inf) { *o = *B; return; }
    if (B->inf) { *o = *A; return; }
    uint64_t lam;
    if (A->x == B->x) {
        if (addp(A->y, B->y) == 0) { o->inf = 1; return; }
        uint64_t num = addp(mulmod(3, mulmod(A->x, A->x)), 1);      /* 3x^2 + a, a = 1 */
        lam = mulmod(num, invp(mulmod(2, A->y)));
    } else {
        lam = mulmod(subp(B->y, A->y), invp(subp(B->x, A->x)));
    }
    uint64_t x3 = subp(subp(mulmod(lam, lam), A->x), B->x);
    uint64_t y3 = subp(mulmod(lam, subp(A->x, x3)), A->y);
    o->x = x3; o->y = y3; o->inf = 0;
}

static void pmul(Pt *o, uint64_t k, const Pt *A) {
    Pt acc = *A, res = {0, 0, 1};
    while (k) { if (k & 1) padd(&res, &res, &acc); padd(&acc, &acc, &acc); k >>= 1; }
    *o = res;
}

static void start_walk(Pt *pt, uint64_t *a, uint64_t *b, uint64_t *seed) {
    *seed = *seed * 6364136223846793005ULL + 1442695040888963407ULL;
    *a = *seed % R;
    *b = (*seed >> 11) % R;
    Pt u, v;
    pmul(&u, *a, &(Pt){GX, GY, 0});
    pmul(&v, *b, &(Pt){QX, QY, 0});
    padd(pt, &u, &v);
}

static void *worker(void *arg) {
    uint64_t seed = (uint64_t)(uintptr_t)arg * 0x9E3779B97F4A7C15ULL + 12345;
    uint64_t a, b, steps = 0;
    Pt pt;
    start_walk(&pt, &a, &b, &seed);
    while (!atomic_load_explicit(&found, memory_order_relaxed)) {
        uint64_t j = pt.x & (NADD - 1);
        padd(&pt, &pt, &(Pt){mx[j], my[j], 0});
        a = addr(a, mc[j]); b = addr(b, md[j]);
        steps++;
        if (!pt.inf && !(pt.x & ((1ULL << DBITS) - 1))) {   /* distinguished point */
            /* Canonical representative under the negation map: even y. */
            uint64_t ca = a, cb = b;
            if (pt.y & 1) { ca = a ? R - a : 0; cb = b ? R - b : 0; }
            pthread_mutex_lock(&lock);
            Ent *e = &tbl[pt.x * 0x9E3779B97F4A7C15ULL >> (64 - TBL_BITS)];
            if (!e->used) { e->x = pt.x; e->a = ca; e->b = cb; e->used = 1; }
            else if (e->x == pt.x && e->a != ca) {
                /* ca G + cb Q = e->a G + e->b Q  =>  (e->b - cb) k = ca - e->a  (mod r) */
                uint64_t den = e->b >= cb ? e->b - cb : R - cb + e->b;
                uint64_t num = ca >= e->a ? ca - e->a : R - e->a + ca;
                if (den) {
                    answer = gmul(num, powmod(den, R - 2, R), R);
                    atomic_store(&found, 1);
                }
            }
            pthread_mutex_unlock(&lock);
            if (atomic_load(&found)) break;
            start_walk(&pt, &a, &b, &seed);           /* a new walk from a fresh start */
        } else if (pt.inf) {
            start_walk(&pt, &a, &b, &seed);
        }
    }
    atomic_fetch_add(&total_steps, steps);
    return NULL;
}

int main(int argc, char **argv) {
    int threads = argc > 1 ? atoi(argv[1]) : 20;
    if (threads < 1) threads = 1;
    if (threads > 256) threads = 256;                 /* pthread_t th[256] */
    for (uint64_t c = 5; c < 1000000; c += 4) {      /* p = 3 mod 4 <=> c = 1 mod 4 */
        P = ~0ULL - c + 1; R = (P + 1) / 4;
        if (is_prime(P) && is_prime(R)) { C = c; break; }
    }
    if (!C) { fprintf(stderr, "no suitable prime p found\n"); return 1; }
    printf("p = 2^64 - %llu (prime, 3 mod 4);  r = (p+1)/4 is prime, %.2f bits\n",
           (unsigned long long)C, log2((double)R));
    Pt g = {0, 0, 1};                                 /* generator of the order-r subgroup */
    for (uint64_t ctr = 0; g.inf && ctr < 1000000; ctr++) {
        uint64_t x = (0x123456789ABCDEFULL ^ C) + ctr;
        uint64_t rhs = addp(mulmod(x, mulmod(x, x)), x);
        uint64_t y = powmod(rhs, (P + 1) / 4, P);
        if (gmul(y, y, P) != rhs) continue;            /* x^3 + x is a non-residue */
        Pt p0 = {x, y, 0};
        pmul(&g, 4, &p0);
    }
    if (g.inf) { fprintf(stderr, "no suitable generator found\n"); return 1; }
    GX = g.x; GY = g.y;
    uint64_t k = 0xDEADBEEFCAFEBABEULL % R;
    Pt q; pmul(&q, k, &g); QX = q.x; QY = q.y;
    for (int j = 0; j < NADD; j++) {
        mc[j] = ((uint64_t)j * 0x2545F4914F6CDD1DULL + 77) % R;
        md[j] = ((uint64_t)j * 0x9E3779B97F4A7C15ULL + 99) % R;
        Pt u, v; pmul(&u, mc[j], &g); pmul(&v, md[j], &q);
        padd(&u, &u, &v); mx[j] = u.x; my[j] = u.y;
    }
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    pthread_t th[256];
    for (long i = 0; i < threads; i++) pthread_create(&th[i], 0, worker, (void *)i);
    for (int i = 0; i < threads; i++) pthread_join(th[i], 0);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double secs = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;
    uint64_t steps = atomic_load(&total_steps);
    printf("threads            : %d\n", threads);
    printf("secret k           : %llu\n", (unsigned long long)k);
    printf("recovered k        : %llu  %s\n", (unsigned long long)answer,
           answer == k ? "CORRECT" : "WRONG");
    printf("group additions    : %llu (2^%.2f; theory sqrt(pi*r/4) = 2^%.2f)\n",
           (unsigned long long)steps, log2((double)steps),
           log2(0.8862 * sqrt((double)R)));
    printf("wall time          : %.1f s\n", secs);
    printf("throughput         : %.3e additions/s in total, %.3e per thread\n",
           steps / secs, steps / secs / threads);
    return answer == k ? 0 : 1;
}
