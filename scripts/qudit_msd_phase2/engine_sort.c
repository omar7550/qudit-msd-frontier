/*
 * Engine 2 (sort-scan, p in {3, 5, 7, 11, 13}): exact enumeration of every word of
 * weight <= W in the dual of a matrix over F_p.
 *
 * Written independently of engine_hash.c; the two programs share no code and differ across
 * every layer:
 *   - shortened matrix G_0 is built from the left kernel of [H_S | I] and put into backward-pivot
 *     reduced echelon form (pivots chosen from the last column downwards);
 *   - vectors keep one digit per byte and add eight bytes in parallel;
 *   - keys are exact base-p values in up to three 64-bit words computed digit by digit;
 *   - combinations are scaled so the LAST nonzero digit is 1 and partitioned by the projective
 *     class of the LAST tau_ digits;
 *   - equal sums are found by sorting the stored combinations and probing via a bucket directory
 *     (no hash table anywhere);
 *   - triples are built as single + pair rather than pair + single.
 *
 * Build: gcc -std=c11 -O3 -Wall -Wextra -Werror -DNDEBUG -fsanitize=undefined -fno-sanitize-recover=all -pthread
 */
#define _POSIX_C_SOURCE 200809L
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { RP = 48, NMAX = 1023, TERMS = 8, PMAX = 13 };

typedef union { uint8_t d[RP]; uint64_t q[RP / 8]; } bvec;
typedef struct { uint64_t k2, k1, k0, desc; uint32_t dx; } srec;
typedef struct { uint8_t w; uint8_t co[TERMS]; uint16_t col[TERMS]; } wrec;

typedef struct {
    char guard_a[128];
    int tid, rc, live;
    pthread_t th;
    srec *st;
    size_t nst, capst;
    size_t *dir;
    uint32_t *tg;
    wrec *wr;
    size_t nwr, capwr;
    uint64_t *zero;
    size_t nzero, capzero;
    unsigned long long seen;
    char guard_b[128];
} job_t;

static int p_, rho_, nc_, tau_, ups_, wmax_, asz_, ast_, dmax_, nthr_ = 1;
static long sv_, nd_;
static int inv_[PMAX + 1], mt_[PMAX + 1][PMAX + 1];
static uint8_t *cols_;
static int *label_;
static bvec *sc_;
static uint64_t pw_[RP];
static int lo_dir_;
static uint8_t *sufd_;
static long *rep_;
static long ncls_;
static uint32_t *g1s_, *g2s_;
static uint16_t *g1c_, *g2i_, *g2j_;
static uint8_t *g1a_, *g2a_, *g2b_;
static size_t maxw_ = 4000000;
static double began_;
static long every_;
static long first_ = -1;
static int stop_on_word_ = 0;
static atomic_int found_any_ = 0;

static void bail(int code, const char *msg)
{
    fprintf(stderr, "engine_sort: fatal: %s\n", msg);
    fflush(stderr);
    exit(code);
}

static void *zalloc(size_t n, size_t sz)
{
    void *q = calloc(n ? n : 1, sz);
    if (!q) bail(12, "out of memory");
    return q;
}

static double wall(void)
{
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) return 0.0;
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int ok_prime(int p)
{
    return p == 3 || p == 5 || p == 7 || p == 11 || p == 13;
}

static uint64_t addk_;

/* Digits are <= p - 1 <= 12, so byte sums are <= 24 < 128; adding 128 - p sets bit 7 iff >= p. */
static inline void badd(bvec *r, const bvec *a, const bvec *b)
{
    const uint64_t pm = (uint64_t)(unsigned)p_, kk = addk_;
    for (unsigned i = 0; i < RP / 8; i++) {
        uint64_t t = a->q[i] + b->q[i];
        uint64_t m = ((t + kk) >> 7) & 0x0101010101010101ULL;
        r->q[i] = t - m * pm;
    }
}

static inline long sufval(const bvec *v)
{
    long s = 0;
    for (int i = tau_ - 1; i >= 0; i--) s = s * p_ + v->d[rho_ - tau_ + i];
    return s;
}

static unsigned k0e_, k1s_, k1e_, k2s_, k2e_, kdir_, kups_;

static inline void keyof(const bvec *v, uint64_t *k0, uint64_t *k1, uint64_t *k2, uint32_t *dx)
{
    uint64_t a = 0, b = 0, c = 0;
    for (unsigned t = 0; t < k0e_; t++) a += (uint64_t)v->d[t] * pw_[t];
    for (unsigned t = k1s_; t < k1e_; t++) b += (uint64_t)v->d[t] * pw_[t - k1s_];
    for (unsigned t = k2s_; t < k2e_; t++) c += (uint64_t)v->d[t] * pw_[t - k2s_];
    uint32_t x = 0;
    for (unsigned i = kups_; i > 0; i--) x = x * (uint32_t)p_ + v->d[kdir_ + i - 1];
    *k0 = a;
    *k1 = b;
    *k2 = c;
    *dx = x;
}

/* descriptor: 4 slots of 14 bits (10 col + 4 coeff) in bits 0..55, size in bits 60..62 */
static inline uint64_t slot(unsigned e, unsigned col, unsigned co)
{
    return ((uint64_t)col | ((uint64_t)co << 10)) << (14u * e);
}

static int unpack(uint64_t d, int *col, int *co)
{
    int s = (int)((d >> 60) & 7u);
    for (int e = 0; e < s; e++) {
        uint64_t x = d >> (14 * e);
        col[e] = (int)(x & 1023u);
        co[e] = (int)((x >> 10) & 15u);
    }
    return s;
}

static int wcmp(const void *x, const void *y)
{
    const wrec *a = x, *b = y;
    if (a->w != b->w) return a->w < b->w ? -1 : 1;
    for (int i = 0; i < a->w; i++)
        if (a->col[i] != b->col[i]) return a->col[i] < b->col[i] ? -1 : 1;
    for (int i = 0; i < a->w; i++)
        if (a->co[i] != b->co[i]) return a->co[i] < b->co[i] ? -1 : 1;
    return 0;
}

static size_t wuniq(wrec *a, size_t n)
{
    if (n < 2) return n;
    qsort(a, n, sizeof(wrec), wcmp);
    size_t u = 1;
    for (size_t x = 1; x < n; x++)
        if (wcmp(&a[u - 1], &a[x]) != 0) a[u++] = a[x];
    return u;
}

static void keep_word(job_t *J, int n, const int *col, const int *co)
{
    int c[2 * TERMS], v[2 * TERMS], m = 0;
    for (int x = 0; x < n; x++) {
        int y = 0;
        while (y < m && c[y] != col[x]) y++;
        if (y == m) { c[m] = col[x]; v[m] = co[x] % p_; m++; }
        else v[y] = (v[y] + co[x]) % p_;
    }
    int k = 0;
    for (int x = 0; x < m; x++)
        if (v[x]) { c[k] = c[x]; v[k] = v[x]; k++; }
    m = k;
    if (m == 0) bail(70, "internal: identical combinations matched");
    for (int x = 0; x < m; x++)
        for (int y = x + 1; y < m; y++)
            if (c[y] < c[x]) { int t = c[x]; c[x] = c[y]; c[y] = t; t = v[x]; v[x] = v[y]; v[y] = t; }
    int iv = inv_[v[0]];
    for (int x = 0; x < m; x++) v[x] = mt_[iv][v[x]];
    for (int t = 0; t < rho_; t++) {
        int s = 0;
        for (int x = 0; x < m; x++) s += v[x] * cols_[(size_t)c[x] * (size_t)rho_ + (size_t)t];
        if (s % p_) bail(71, "internal: word failed verification");
    }
    if (m > wmax_ || m > TERMS) return;
    if (J->nwr == J->capwr) {
        size_t nc;
        if (!J->capwr) nc = 512;
        else if (J->capwr > SIZE_MAX / 2) nc = maxw_;
        else nc = J->capwr * 2;
        if (nc > maxw_) {
            J->nwr = wuniq(J->wr, J->nwr);
            nc = maxw_;
            if (2 * J->nwr > nc) bail(4, "too many distinct word records; lower the weight bound");
        }
        if (nc > J->capwr) {
            if (nc > SIZE_MAX / sizeof(wrec)) bail(12, "record capacity overflow");
            wrec *q = realloc(J->wr, nc * sizeof(wrec));
            if (!q) bail(12, "out of memory");
            J->wr = q;
            J->capwr = nc;
        }
    }
    wrec *r = &J->wr[J->nwr++];
    memset(r, 0, sizeof *r);
    r->w = (uint8_t)m;
    for (int x = 0; x < m && x < TERMS; x++) { r->col[x] = (uint16_t)c[x]; r->co[x] = (uint8_t)v[x]; }
    if (stop_on_word_) atomic_store(&found_any_, 1);
}

static void direct_sum(int n, const int *col, const int *co, int *out)
{
    for (int t = 0; t < rho_; t++) {
        int s = 0;
        for (int x = 0; x < n; x++) s += co[x] * cols_[(size_t)col[x] * (size_t)rho_ + (size_t)t];
        out[t] = s % p_;
    }
}

static void pair_up(job_t *J, uint64_t da, uint64_t db)
{
    int ca[TERMS], va[TERMS], cb[TERMS], vb[TERMS], sa[RP], sb[RP];
    int na = unpack(da, ca, va), nb = unpack(db, cb, vb);
    direct_sum(na, ca, va, sa);
    direct_sum(nb, cb, vb, sb);
    int lam = 0;
    for (int t = rho_ - 1; t >= 0; t--)
        if (sb[t]) { lam = mt_[sa[t]][inv_[sb[t]]]; break; }
    if (!lam) bail(72, "internal: zero sum in the sorted store");
    for (int t = 0; t < rho_; t++)
        if (sa[t] != mt_[lam][sb[t]]) bail(73, "internal: equal keys without proportional sums");
    int col[2 * TERMS], co[2 * TERMS], n = 0;
    for (int x = 0; x < na; x++) { col[n] = ca[x]; co[n] = va[x]; n++; }
    for (int x = 0; x < nb; x++) { col[n] = cb[x]; co[n] = (p_ - mt_[lam][vb[x]]) % p_; n++; }
    keep_word(J, n, col, co);
}

enum { ZEROCAP = 4096 };

static void solo(job_t *J, uint64_t d)
{
    int col[TERMS], co[TERMS];
    int n = unpack(d, col, co);
    keep_word(J, n, col, co);
    if (J->nzero == J->capzero) {
        size_t nc = J->capzero ? J->capzero * 2 : 64;
        if (nc > ZEROCAP) bail(4, "too many combinations with vanishing sum; lower the weight bound");
        uint64_t *q = realloc(J->zero, nc * sizeof(uint64_t));
        if (!q) bail(12, "out of memory");
        J->zero = q;
        J->capzero = nc;
    }
    J->zero[J->nzero++] = d;
}

static void vanishing_pairs(job_t *J)
{
    int ca[TERMS], va[TERMS], cb[TERMS], vb[TERMS], col[2 * TERMS], co[2 * TERMS];
    for (size_t x = 0; x < J->nzero; x++)
        for (size_t y = x + 1; y < J->nzero; y++) {
            int na = unpack(J->zero[x], ca, va), nb = unpack(J->zero[y], cb, vb);
            if (na + nb > wmax_) continue;
            for (int lam = 1; lam < p_; lam++) {
                int n = 0;
                for (int i = 0; i < na; i++) { col[n] = ca[i]; co[n] = va[i]; n++; }
                for (int i = 0; i < nb; i++) { col[n] = cb[i]; co[n] = mt_[lam][vb[i]]; n++; }
                keep_word(J, n, col, co);
            }
        }
    J->nzero = 0;
}

static int scale_last(bvec *v)
{
    int t = rho_ - 1;
    while (t >= 0 && !v->d[t]) t--;
    if (t < 0) return 0;
    int iv = inv_[v->d[t]];
    if (iv != 1)
        for (int u = 0; u <= t; u++) v->d[u] = (uint8_t)mt_[iv][v->d[u]];
    return 1;
}

static void stash(job_t *J, const bvec *v, uint64_t desc)
{
    if (J->nst == J->capst) {
        if (J->capst > SIZE_MAX / 2) bail(12, "store capacity overflow");
        size_t nc = J->capst ? J->capst * 2 : 4096;
        if (nc > SIZE_MAX / sizeof(srec)) bail(12, "store capacity overflow");
        srec *q = realloc(J->st, nc * sizeof(srec));
        if (!q) bail(12, "out of memory");
        J->st = q;
        J->capst = nc;
    }
    srec *r = &J->st[J->nst++];
    keyof(v, &r->k0, &r->k1, &r->k2, &r->dx);
    r->desc = desc;
}

static int scmp(const void *x, const void *y)
{
    const srec *a = x, *b = y;
    if (a->dx != b->dx) return a->dx < b->dx ? -1 : 1;
    if (a->k2 != b->k2) return a->k2 < b->k2 ? -1 : 1;
    if (a->k1 != b->k1) return a->k1 < b->k1 ? -1 : 1;
    if (a->k0 != b->k0) return a->k0 < b->k0 ? -1 : 1;
    if (a->desc != b->desc) return a->desc < b->desc ? -1 : 1;
    return 0;
}

static inline const bvec *scol(unsigned a, unsigned c)
{
    return sc_ + (size_t)(a - 1u) * (size_t)(unsigned)nc_ + c;
}

static inline void handle(job_t *J, int zero_class, bvec *v, uint64_t desc, int mode)
{
    J->seen++;
    if (zero_class) {
        if (!scale_last(v)) { solo(J, desc); return; }
    }
    if (!mode) { stash(J, v, desc); return; }
    uint64_t k0, k1, k2;
    uint32_t dx;
    keyof(v, &k0, &k1, &k2, &dx);
    for (size_t x = J->dir[dx]; x < J->dir[dx + 1]; x++)
        if (J->st[x].k0 == k0 && J->st[x].k1 == k1 && J->st[x].k2 == k2) pair_up(J, J->st[x].desc, desc);
}

static inline size_t first_above(const uint16_t *a, size_t lo, size_t hi, int bound)
{
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if ((int)a[mid] > bound) hi = mid; else lo = mid + 1;
    }
    return lo;
}

static void enumerate(job_t *J, long cls, int size, int mode)
{
    const int zc = cls == 0;
    const long r = rep_[cls];
    const uint64_t sz = (uint64_t)(unsigned)size << 60;
    bvec w, u;
    if (size == 1) {
        for (size_t o = g1s_[r]; o < g1s_[r + 1]; o++) {
            if (zc && g1a_[o] != 1) continue;
            w = *scol(g1a_[o], g1c_[o]);
            handle(J, zc, &w, sz | slot(0, g1c_[o], g1a_[o]), mode);
        }
        return;
    }
    for (long q = 0; q < sv_; q++) {
        if (stop_on_word_ && atomic_load(&found_any_)) return;
        long T = J->tg[q];
        if (size == 2) {
            size_t s0 = g1s_[q], s1 = g1s_[q + 1], t0 = g1s_[T], t1 = g1s_[T + 1];
            if (s0 == s1 || t0 == t1) continue;
            for (size_t o = s0; o < s1; o++) {
                if (zc && g1a_[o] != 1) continue;
                const bvec *a = scol(g1a_[o], g1c_[o]);
                uint64_t d0 = sz | slot(0, g1c_[o], g1a_[o]);
                for (size_t e = first_above(g1c_, t0, t1, g1c_[o]); e < t1; e++) {
                    badd(&w, a, scol(g1a_[e], g1c_[e]));
                    handle(J, zc, &w, d0 | slot(1, g1c_[e], g1a_[e]), mode);
                }
            }
        } else if (size == 3) {
            size_t s0 = g1s_[q], s1 = g1s_[q + 1], t0 = g2s_[T], t1 = g2s_[T + 1];
            if (s0 == s1 || t0 == t1) continue;
            for (size_t o = s0; o < s1; o++) {
                if (zc && g1a_[o] != 1) continue;
                const bvec *a = scol(g1a_[o], g1c_[o]);
                uint64_t d0 = sz | slot(0, g1c_[o], g1a_[o]);
                for (size_t e = first_above(g2i_, t0, t1, g1c_[o]); e < t1; e++) {
                    badd(&u, a, scol(g2a_[e], g2i_[e]));
                    badd(&w, &u, scol(g2b_[e], g2j_[e]));
                    handle(J, zc, &w, d0 | slot(1, g2i_[e], g2a_[e]) | slot(2, g2j_[e], g2b_[e]), mode);
                }
            }
        } else {
            size_t s0 = g2s_[q], s1 = g2s_[q + 1], t0 = g2s_[T], t1 = g2s_[T + 1];
            if (s0 == s1 || t0 == t1) continue;
            for (size_t o = s0; o < s1; o++) {
                if (zc && g2a_[o] != 1) continue;
                bvec a;
                badd(&a, scol(g2a_[o], g2i_[o]), scol(g2b_[o], g2j_[o]));
                uint64_t d0 = sz | slot(0, g2i_[o], g2a_[o]) | slot(1, g2j_[o], g2b_[o]);
                for (size_t e = first_above(g2i_, t0, t1, g2j_[o]); e < t1; e++) {
                    badd(&u, &a, scol(g2a_[e], g2i_[e]));
                    badd(&w, &u, scol(g2b_[e], g2j_[e]));
                    handle(J, zc, &w, d0 | slot(2, g2i_[e], g2a_[e]) | slot(3, g2j_[e], g2b_[e]), mode);
                }
            }
        }
    }
}

static void do_class(job_t *J, long cls)
{
    const long r = rep_[cls];
    for (long q = 0; q < sv_; q++) {
        long t = 0;
        for (int i = tau_ - 1; i >= 0; i--) {
            int dgt = sufd_[(size_t)r * (size_t)(tau_ ? tau_ : 1) + (size_t)i] - sufd_[(size_t)q * (size_t)(tau_ ? tau_ : 1) + (size_t)i];
            if (dgt < 0) dgt += p_;
            t = t * p_ + dgt;
        }
        J->tg[q] = (uint32_t)t;
    }
    J->nst = 0;
    for (int s = 1; s <= ast_; s++) enumerate(J, cls, s, 0);
    if (J->nst > 1) qsort(J->st, J->nst, sizeof(srec), scmp);
    for (size_t x = 0; x < J->nst;) {
        size_t y = x + 1;
        while (y < J->nst && J->st[y].dx == J->st[x].dx && J->st[y].k2 == J->st[x].k2 &&
               J->st[y].k1 == J->st[x].k1 && J->st[y].k0 == J->st[x].k0) y++;
        for (size_t a = x; a < y; a++)
            for (size_t b = a + 1; b < y; b++)
                if ((int)((J->st[a].desc >> 60) & 7u) + (int)((J->st[b].desc >> 60) & 7u) <= wmax_)
                    pair_up(J, J->st[a].desc, J->st[b].desc);
        x = y;
    }
    if (asz_ > ast_) {
        memset(J->dir, 0, (size_t)(nd_ + 2) * sizeof(size_t));
        for (size_t x = 0; x < J->nst; x++) J->dir[J->st[x].dx + 1]++;
        for (long x = 0; x < nd_; x++) {
            if (J->dir[x + 1] > SIZE_MAX - J->dir[x]) bail(12, "directory offset overflow");
            J->dir[x + 1] += J->dir[x];
        }
        enumerate(J, cls, asz_, 1);
    }
    if (cls == 0) vanishing_pairs(J);
}

static void *run(void *arg)
{
    job_t *J = arg;
    const long stop = (first_ >= 0 && first_ < ncls_) ? first_ : ncls_;
    for (long c = J->tid; c < stop; c += nthr_) {
        if (stop_on_word_ && atomic_load(&found_any_)) break;
        if (J->tid == 0 && every_ && c && (c / nthr_) % every_ == 0)
            fprintf(stderr, "engine_sort: progress class %ld of %ld, %.0f s\n", c, stop, wall() - began_);
        do_class(J, c);
    }
    J->rc = 0;
    return NULL;
}

static long ipw(long b, int e)
{
    long r = 1;
    for (int i = 0; i < e; i++) {
        if (r > 2000000000L / b) bail(2, "parameter overflow");
        r *= b;
    }
    return r;
}

static uint64_t parse_u64_strict(const char *s, uint64_t lo, uint64_t hi, const char *msg)
{
    if (!s || !*s) bail(2, msg);
    for (const unsigned char *q = (const unsigned char *)s; *q; q++)
        if (!isdigit(*q)) bail(2, msg);
    errno = 0;
    char *end = NULL;
    unsigned long long v = strtoull(s, &end, 10);
    if (errno != 0 || !end || *end != '\0' || v < lo || v > hi) bail(2, msg);
    return (uint64_t)v;
}

static int next_tok(FILE *f, char *buf, size_t cap)
{
    int ch;
    do {
        ch = fgetc(f);
        if (ch == EOF) return 0;
        if (ch == '\0') bail(2, "bad input: embedded NUL");
    } while (isspace((unsigned char)ch));
    size_t n = 0;
    while (ch != EOF && !isspace((unsigned char)ch)) {
        if (ch == '\0') bail(2, "bad input: embedded NUL");
        if (n + 1 >= cap) bail(2, "bad input: token too long");
        buf[n++] = (char)ch;
        ch = fgetc(f);
    }
    buf[n] = '\0';
    return 1;
}

static void expect_eof(FILE *f)
{
    int ch;
    do {
        ch = fgetc(f);
        if (ch == EOF) return;
        if (ch == '\0') bail(2, "bad input: embedded NUL");
    } while (isspace((unsigned char)ch));
    bail(2, "bad input: trailing tokens");
}

static long getnum(FILE *f)
{
    char tok[64];
    if (!next_tok(f, tok, sizeof tok)) bail(2, "bad input: number expected");
    return (long)parse_u64_strict(tok, 0, 100000000ULL, "bad input: number out of range");
}

static int read_job(const char *path)
{
    FILE *f = fopen(path, "r");
    if (!f) bail(2, "cannot open the job file");
    char tag[16];
    if (!next_tok(f, tag, sizeof tag)) bail(2, "bad input: empty job");
    if (strcmp(tag, "MAT") == 0) {
        p_ = (int)getnum(f);
        rho_ = (int)getnum(f);
        nc_ = (int)getnum(f);
        if (!ok_prime(p_)) bail(2, "p must be 3, 5, 7, 11 or 13");
        if (rho_ < 1 || rho_ > RP || nc_ < 1 || nc_ > NMAX) bail(2, "matrix size out of range");
        cols_ = zalloc((size_t)nc_ * (size_t)rho_, 1);
        label_ = zalloc((size_t)nc_, sizeof(int));
        for (int t = 0; t < rho_; t++)
            for (int c = 0; c < nc_; c++) {
                long v = getnum(f);
                if (v >= p_) bail(2, "matrix entry not reduced");
                cols_[(size_t)c * (size_t)rho_ + (size_t)t] = (uint8_t)v;
            }
        expect_eof(f);
        for (int c = 0; c < nc_; c++) label_[c] = c + 1;
        fclose(f);
        printf("input matrix p=%d rows=%d columns=%d\n", p_, rho_, nc_);
        return 0;
    }
    if (strcmp(tag, "RM") != 0) bail(2, "bad input: unknown job type");
    p_ = (int)getnum(f);
    int m = (int)getnum(f), r = (int)getnum(f);
    if (!ok_prime(p_)) bail(2, "p must be 3, 5, 7, 11 or 13");
    if (m < 1 || m > 7) bail(2, "m out of range");
    long N = ipw(p_, m);
    if (N > 4096) bail(2, "p^m too large");
    if (!next_tok(f, tag, sizeof tag) || strcmp(tag, "S") != 0) bail(2, "bad input: S expected");
    int k = (int)getnum(f);
    if (k >= N) bail(2, "too many punctures");
    int *S = zalloc((size_t)k, sizeof(int));
    uint8_t *punct = zalloc((size_t)N, 1);
    for (int x = 0; x < k; x++) {
        long v = getnum(f);
        if (v < 1 || v > N) bail(2, "puncture out of range");
        if (punct[v - 1]) bail(2, "repeated puncture");
        punct[v - 1] = 1;
        S[x] = (int)(v - 1);
    }
    expect_eof(f);
    fclose(f);
    for (int a = 1; a < p_; a++)
        for (int b = 1; b < p_; b++)
            if (a * b % p_ == 1) inv_[a] = b;
    int xs[8], es[8];
    long D = 0;
    for (long e = 0; e < N; e++) {
        long y = e;
        int tot = 0;
        for (int i = 0; i < m; i++) { tot += (int)(y % p_); y /= p_; }
        if (tot <= r) D++;
    }
    int *H = zalloc((size_t)D * (size_t)N, sizeof(int));
    long row = 0;
    for (long e = 0; e < N; e++) {
        long y = e;
        int tot = 0;
        for (int i = 0; i < m; i++) { es[i] = (int)(y % p_); tot += es[i]; y /= p_; }
        if (tot > r) continue;
        for (long c = 0; c < N; c++) {
            long z = c;
            for (int i = 0; i < m; i++) { xs[i] = (int)(z % p_); z /= p_; }
            int val = 1;
            for (int i = 0; i < m; i++) {
                int pwv = 1;
                for (int j = 0; j < es[i]; j++) pwv = pwv * xs[i] % p_;
                val = val * pwv % p_;
            }
            H[(size_t)row * (size_t)N + (size_t)c] = val;
        }
        row++;
    }
    int width = k + (int)D;
    int *A = zalloc((size_t)D * (size_t)width, sizeof(int));
    for (long a = 0; a < D; a++) {
        for (int x = 0; x < k; x++) A[(size_t)a * (size_t)width + (size_t)x] = H[(size_t)a * (size_t)N + (size_t)S[x]];
        A[(size_t)a * (size_t)width + (size_t)k + (size_t)a] = 1;
    }
    long rk = 0;
    for (int x = 0; x < k && rk < D; x++) {
        long piv = -1;
        for (long a = rk; a < D; a++)
            if (A[(size_t)a * (size_t)width + (size_t)x]) { piv = a; break; }
        if (piv < 0) continue;
        if (piv != rk)
            for (int y = 0; y < width; y++) {
                int t = A[(size_t)rk * (size_t)width + (size_t)y];
                A[(size_t)rk * (size_t)width + (size_t)y] = A[(size_t)piv * (size_t)width + (size_t)y];
                A[(size_t)piv * (size_t)width + (size_t)y] = t;
            }
        int iv = inv_[A[(size_t)rk * (size_t)width + (size_t)x]];
        for (int y = 0; y < width; y++) A[(size_t)rk * (size_t)width + (size_t)y] = A[(size_t)rk * (size_t)width + (size_t)y] * iv % p_;
        for (long a = rk + 1; a < D; a++) {
            int fac = A[(size_t)a * (size_t)width + (size_t)x];
            if (!fac) continue;
            for (int y = 0; y < width; y++)
                A[(size_t)a * (size_t)width + (size_t)y] = (A[(size_t)a * (size_t)width + (size_t)y] + (p_ - fac) * A[(size_t)rk * (size_t)width + (size_t)y]) % p_;
        }
        rk++;
    }
    printf("input rm p=%d m=%d r=%d N=%ld dim=%ld k=%d rank_S=%ld\n", p_, m, r, N, D, k, rk);
    if (rk != k) { free(A); free(H); free(S); free(punct); return 1; }
    rho_ = (int)(D - k);
    nc_ = (int)(N - k);
    if (rho_ < 1 || rho_ > RP || nc_ > NMAX) bail(2, "shortened matrix size out of range");
    int *G = zalloc((size_t)rho_ * (size_t)nc_, sizeof(int));
    label_ = zalloc((size_t)nc_, sizeof(int));
    {
        int cc = 0;
        for (long c = 0; c < N; c++)
            if (!punct[c]) label_[cc++] = (int)c + 1;
    }
    for (int t = 0; t < rho_; t++) {
        const int *y = &A[(size_t)(k + t) * (size_t)width + (size_t)k];
        for (int x = 0; x < k; x++)
            if (A[(size_t)(k + t) * (size_t)width + (size_t)x]) bail(74, "internal: kernel row not reduced");
        int cc = 0;
        for (long c = 0; c < N; c++) {
            int s = 0;
            for (long a = 0; a < D; a++) s = (s + y[a] * H[(size_t)a * (size_t)N + (size_t)c]) % p_;
            if (punct[c]) {
                if (s) bail(74, "internal: shortened row is nonzero on a puncture");
                continue;
            }
            G[(size_t)t * (size_t)nc_ + (size_t)cc++] = s;
        }
    }
    int done = 0;
    for (int c = nc_ - 1; c >= 0 && done < rho_; c--) {
        int piv = -1;
        for (int t = done; t < rho_; t++)
            if (G[(size_t)t * (size_t)nc_ + (size_t)c]) { piv = t; break; }
        if (piv < 0) continue;
        if (piv != done)
            for (int y = 0; y < nc_; y++) {
                int t = G[(size_t)done * (size_t)nc_ + (size_t)y];
                G[(size_t)done * (size_t)nc_ + (size_t)y] = G[(size_t)piv * (size_t)nc_ + (size_t)y];
                G[(size_t)piv * (size_t)nc_ + (size_t)y] = t;
            }
        int iv = inv_[G[(size_t)done * (size_t)nc_ + (size_t)c]];
        for (int y = 0; y < nc_; y++) G[(size_t)done * (size_t)nc_ + (size_t)y] = G[(size_t)done * (size_t)nc_ + (size_t)y] * iv % p_;
        for (int t = 0; t < rho_; t++) {
            int fac = G[(size_t)t * (size_t)nc_ + (size_t)c];
            if (t == done || !fac) continue;
            for (int y = 0; y < nc_; y++)
                G[(size_t)t * (size_t)nc_ + (size_t)y] = (G[(size_t)t * (size_t)nc_ + (size_t)y] + (p_ - fac) * G[(size_t)done * (size_t)nc_ + (size_t)y]) % p_;
        }
        done++;
    }
    if (done != rho_) bail(74, "internal: shortened matrix lost rank");
    cols_ = zalloc((size_t)nc_ * (size_t)rho_, 1);
    for (int t = 0; t < rho_; t++)
        for (int c = 0; c < nc_; c++) cols_[(size_t)c * (size_t)rho_ + (size_t)t] = (uint8_t)G[(size_t)t * (size_t)nc_ + (size_t)c];
    free(G);
    free(A);
    free(H);
    free(S);
    free(punct);
    return 0;
}

static double ncomb(int n, int s)
{
    double c = 1.0;
    for (int i = 0; i < s; i++) c = c * (double)(n - i) / (double)(i + 1);
    for (int i = 1; i < s; i++) c *= (double)(p_ - 1);
    return c;
}

static void prepare(int tau_arg)
{
    for (int a = 1; a < p_; a++)
        for (int b = 1; b < p_; b++)
            if (a * b % p_ == 1) inv_[a] = b;
    for (int a = 0; a < p_; a++)
        for (int b = 0; b < p_; b++) mt_[a][b] = a * b % p_;
    dmax_ = 0;
    {
        uint64_t v = 1;
        while (v <= UINT64_MAX / (uint64_t)p_) { v *= (uint64_t)p_; dmax_++; }
    }
    if (rho_ > 3 * dmax_) bail(2, "too many rows for three key words");
    pw_[0] = 1;
    for (int t = 1; t < RP; t++) pw_[t] = t < dmax_ ? pw_[t - 1] * (uint64_t)p_ : 0;
    asz_ = (wmax_ + 1) / 2;
    ast_ = wmax_ / 2;
    double store = 0.0;
    for (int s = 1; s <= ast_; s++) store += ncomb(nc_, s);
    double work = ncomb(nc_, asz_);
    if (tau_arg >= 0) tau_ = tau_arg;
    else {
        tau_ = 0;
        while (tau_ < 8 && tau_ < rho_) {
            double ncl = tau_ == 0 ? 1.0 : (double)ipw(p_, tau_) / (double)(p_ - 1);
            if (store / ncl <= 30000.0 && (work < 1e7 || ncl >= 64.0)) break;
            if ((double)ipw(p_, tau_) * (double)p_ > 100000.0) break;
            tau_++;
        }
    }
    if (tau_ > 8 || tau_ > rho_) bail(2, "suffix length out of range");
    sv_ = ipw(p_, tau_);
    if (sv_ > 5000000L) bail(2, "suffix table too large");
    double per = store * (double)(p_ - 1) / (double)sv_;
    ups_ = 0;
    while (ups_ < 8 && ups_ < rho_ - tau_ && (double)ipw(p_, ups_ + 1) <= per / 2.0 && (double)ipw(p_, ups_) * (double)p_ <= 2e6) ups_++;
    nd_ = ipw(p_, ups_);
    lo_dir_ = rho_ - tau_ - ups_;
    k0e_ = (unsigned)(rho_ < dmax_ ? rho_ : dmax_);
    k1s_ = (unsigned)dmax_;
    k1e_ = (unsigned)(rho_ > dmax_ ? (rho_ < 2 * dmax_ ? rho_ : 2 * dmax_) : dmax_);
    k2s_ = (unsigned)(2 * dmax_);
    k2e_ = (unsigned)(rho_ > 2 * dmax_ ? rho_ : 2 * dmax_);
    kdir_ = (unsigned)lo_dir_;
    kups_ = (unsigned)ups_;
    addk_ = (uint64_t)(128u - (unsigned)p_) * 0x0101010101010101ULL;
    sc_ = zalloc((size_t)(p_ - 1) * (size_t)nc_, sizeof(bvec));
    for (int c = 0; c < nc_; c++)
        for (int a = 1; a < p_; a++)
            for (int t = 0; t < rho_; t++)
                sc_[(size_t)(a - 1) * (size_t)nc_ + (size_t)c].d[t] = (uint8_t)mt_[a][cols_[(size_t)c * (size_t)rho_ + (size_t)t]];
    size_t tw = (size_t)(tau_ ? tau_ : 1);
    sufd_ = zalloc((size_t)sv_ * tw, 1);
    for (long q = 0; q < sv_; q++) {
        long y = q;
        for (int i = 0; i < tau_; i++) { sufd_[(size_t)q * tw + (size_t)i] = (uint8_t)(y % p_); y /= p_; }
    }
    rep_ = zalloc((size_t)sv_ + 1, sizeof(long));
    ncls_ = 0;
    rep_[ncls_++] = 0;
    for (long q = 1; q < sv_; q++) {
        int top = tau_ - 1;
        while (top >= 0 && !sufd_[(size_t)q * tw + (size_t)top]) top--;
        if (sufd_[(size_t)q * tw + (size_t)top] == 1) rep_[ncls_++] = q;
    }
    size_t e1 = (size_t)nc_ * (size_t)(p_ - 1);
    g1s_ = zalloc((size_t)sv_ + 2, sizeof(uint32_t));
    g1c_ = zalloc(e1, sizeof(uint16_t));
    g1a_ = zalloc(e1, 1);
    for (int pass = 0; pass < 2; pass++) {
        uint32_t *fill = pass ? zalloc((size_t)sv_, sizeof(uint32_t)) : NULL;
        for (int c = 0; c < nc_; c++)
            for (int a = 1; a < p_; a++) {
                long q = sufval(&sc_[(size_t)(a - 1) * (size_t)nc_ + (size_t)c]);
                if (!pass) { g1s_[q + 1]++; continue; }
                size_t pos = (size_t)g1s_[q] + fill[q]++;
                g1c_[pos] = (uint16_t)c;
                g1a_[pos] = (uint8_t)a;
            }
        if (!pass)
            for (long q = 0; q < sv_; q++) g1s_[q + 1] += g1s_[q];
        free(fill);
    }
    if (asz_ >= 3) {
        size_t e2 = (size_t)nc_ * (size_t)(nc_ - 1) / 2 * (size_t)(p_ - 1) * (size_t)(p_ - 1);
        if (e2 > 4000000000u) bail(2, "too many pairs");
        g2s_ = zalloc((size_t)sv_ + 2, sizeof(uint32_t));
        g2i_ = zalloc(e2, sizeof(uint16_t));
        g2j_ = zalloc(e2, sizeof(uint16_t));
        g2a_ = zalloc(e2, 1);
        g2b_ = zalloc(e2, 1);
        for (int pass = 0; pass < 2; pass++) {
            uint32_t *fill = pass ? zalloc((size_t)sv_, sizeof(uint32_t)) : NULL;
            bvec u;
            for (int i = 0; i < nc_; i++)
                for (int j = i + 1; j < nc_; j++)
                    for (int a = 1; a < p_; a++)
                        for (int b = 1; b < p_; b++) {
                            badd(&u, scol((unsigned)a, (unsigned)i), scol((unsigned)b, (unsigned)j));
                            long q = sufval(&u);
                            if (!pass) { g2s_[q + 1]++; continue; }
                            size_t pos = (size_t)g2s_[q] + fill[q]++;
                            g2i_[pos] = (uint16_t)i;
                            g2j_[pos] = (uint16_t)j;
                            g2a_[pos] = (uint8_t)a;
                            g2b_[pos] = (uint8_t)b;
                        }
            if (!pass)
                for (long q = 0; q < sv_; q++) g2s_[q + 1] += g2s_[q];
            free(fill);
        }
    }
    fprintf(stderr, "engine_sort: p=%d rows=%d columns=%d suffix_digits=%d classes=%ld directory_digits=%d stored_per_class~%.0f\n",
            p_, rho_, nc_, tau_, ncls_, ups_, per);
}

int main(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "usage: engine_sort JOB MAXWEIGHT [--threads T] [--suffix-digits t] [--first-classes n] [--max-records n]\n");
        return 2;
    }
    wmax_ = (int)parse_u64_strict(argv[2], 1, 8, "MAXWEIGHT must be 1..8");
    int tau_arg = -1;
    for (int i = 3; i < argc; i++) {
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthr_ = (int)parse_u64_strict(argv[++i], 1, 64, "bad thread count");
        } else if (strcmp(argv[i], "--suffix-digits") == 0 && i + 1 < argc) {
            tau_arg = (int)parse_u64_strict(argv[++i], 0, 8, "bad suffix length");
        } else if (strcmp(argv[i], "--first-classes") == 0 && i + 1 < argc) {
            first_ = (long)parse_u64_strict(argv[++i], 1, 100000000ULL, "bad class count");
        } else if (strcmp(argv[i], "--stop-on-word") == 0) {
            stop_on_word_ = 1;
        } else if (strcmp(argv[i], "--max-records") == 0 && i + 1 < argc) {
            maxw_ = (size_t)parse_u64_strict(argv[++i], 16, (uint64_t)(SIZE_MAX / sizeof(wrec)), "bad record cap");
        } else bail(2, "unknown argument");
    }
    double t0 = wall();
    printf("engine sort-scan 2\n");
    if (read_job(argv[1])) {
        printf("RESULT rank_deficient\n");
        return 0;
    }
    prepare(tau_arg);
    printf("matrix rows=%d columns=%d\n", rho_, nc_);
    const int partial = stop_on_word_ || (first_ >= 0 && first_ < ncls_);
    printf("max_weight %d mode %s\n", wmax_, partial ? "partial" : "full");
    atomic_store(&found_any_, 0);
    began_ = t0;
    every_ = ncomb(nc_, asz_) > 2e9 ? (ncls_ / nthr_ / 50 > 0 ? ncls_ / nthr_ / 50 : 1) : 0;
    job_t *J = zalloc((size_t)nthr_, sizeof(job_t));
    int broken = 0;
    for (int t = 0; t < nthr_; t++) {
        J[t].tid = t;
        J[t].rc = -1;
        J[t].dir = zalloc((size_t)nd_ + 2, sizeof(size_t));
        J[t].tg = zalloc((size_t)sv_, sizeof(uint32_t));
    }
    for (int t = 0; t < nthr_; t++) {
        int rc = pthread_create(&J[t].th, NULL, run, &J[t]);
        if (rc != 0) {
            fprintf(stderr, "engine_sort: fatal: pthread_create failed for thread %d (error %d)\n", t, rc);
            broken = 1;
            break;
        }
        J[t].live = 1;
    }
    int join_failed = 0;
    for (int t = 0; t < nthr_; t++) {
        if (!J[t].live) continue;
        if (pthread_join(J[t].th, NULL) != 0) {
            broken = 1;
            join_failed = 1;
            continue;
        }
        if (J[t].rc != 0) broken = 1;
    }
    if (broken) {
        fprintf(stderr, "engine_sort: fatal: a worker did not run to completion, no result\n");
        fflush(stderr);
        if (join_failed) _Exit(3);
        return 3;
    }
    size_t total = 0;
    unsigned long long seen = 0;
    for (int t = 0; t < nthr_; t++) { total += J[t].nwr; seen += J[t].seen; }
    wrec *all = zalloc(total, sizeof(wrec));
    size_t n = 0;
    for (int t = 0; t < nthr_; t++)
        for (size_t x = 0; x < J[t].nwr; x++) all[n++] = J[t].wr[x];
    size_t u = wuniq(all, n);
    unsigned long long cnt[9] = {0};
    int minw = 0;
    for (size_t x = 0; x < u; x++) {
        cnt[all[x].w]++;
        if (!minw || all[x].w < minw) minw = all[x].w;
    }
    if (!partial)
        for (int x = 1; x <= wmax_; x++) printf("A %d %llu\n", x, cnt[x] * (unsigned long long)(p_ - 1));
    for (size_t x = 0; x < u; x++) {
        printf("W %d", (int)all[x].w);
        for (int i = 0; i < all[x].w; i++) printf(" %d:%d", label_[all[x].col[i]], (int)all[x].co[i]);
        printf("\n");
    }
    if (partial) {
        if (u) printf("RESULT partial_word_found weight %d\n", minw);
        else printf("RESULT partial_no_word_in_first_classes %ld\n", first_);
    } else if (u) printf("RESULT min_weight %d\n", minw);
    else printf("RESULT none_up_to %d\n", wmax_);
    fprintf(stderr, "engine_sort: combinations=%llu distinct_words=%zu seconds=%.2f threads=%d\n", seen, u, wall() - t0, nthr_);
    if (fflush(stdout) != 0) return 5;
    return 0;
}
