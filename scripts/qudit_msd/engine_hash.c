/*
 * Engine 1: exact enumeration of every word of weight <= W in the dual of a matrix over F_p.
 *
 * Input is either a punctured Reed-Muller job (p, m, r and a 1-indexed puncture set S; the
 * program builds RM_p(r, m), shortens it at S by Gaussian elimination and works on the
 * shortened generator matrix G_0) or a raw matrix.  A word of weight w in the dual of G_0 is a
 * set of w columns of G_0 with nonzero coefficients summing to zero, so the smallest such w is
 * the minimum number of F_p-linearly dependent columns.
 *
 * Method: meet in the middle on column combinations of size <= ceil(W/2).  A combination is a
 * set of columns with nonzero coefficients, taken up to a common scalar.  Two different
 * combinations whose sums are proportional give a dependency on the union of their supports,
 * and every dependency of weight w <= W splits into two combinations of sizes ceil(w/2) and
 * floor(w/2) with proportional sums.  Sums are compared through exact keys: the sum is scaled
 * so that its first nonzero digit is 1 and written as a base-p integer in one or two 64-bit
 * words (no hashing in the comparison; the hash only chooses a table slot).  Every reported
 * word is rebuilt from its two combinations and re-verified digit by digit against the matrix.
 *
 * Memory is bounded by a linear partition: combinations are grouped by the projective class of
 * the first t digits of their sum.  With g(q) the set of sub-combinations whose sum has first
 * digits q, the combinations of class c (representative digits r_c) are exactly the pairs
 * (x in g(q), y in g(r_c - q)), so each class is enumerated without touching the others.
 *
 * Arithmetic: digits are packed 16 per 64-bit limb (4 bits each).  Adding two reduced vectors
 * gives digits <= 2p - 2 <= 12, and one masked subtraction reduces them, with no carry between
 * digits.  Unsigned arithmetic only.
 *
 * Threads: classes are handed out in increasing order under a mutex; the output is the sorted
 * set of distinct words, so it does not depend on the number of threads.  Any failure to
 * create a thread, to allocate memory or to verify a word ends the run with a nonzero exit
 * status and no RESULT line.
 *
 * Build: gcc -std=c11 -O3 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all -pthread
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXL 3u
#define MAXRHO (16u * MAXL)
#define MAXN 1023u
#define MAXT 8u
#define MAXTERMS 8u

typedef struct { uint64_t l[MAXL]; } vec;

typedef struct {
    uint32_t cls;
    uint8_t w;
    uint8_t co[MAXTERMS];
    uint16_t col[MAXTERMS];
} rec;

typedef struct {
    uint64_t cap, mask, cnt;
    uint16_t *fp;
    uint64_t *k0, *k1, *ds;
} table;

typedef struct {
    char pad_front[128];   /* keep the hot counters of different threads on different cache lines */
    unsigned id;
    int status;
    pthread_t th;
    int started;
    table T;
    uint32_t *tgt;
    rec *recs;
    size_t nrec, caprec;
    uint64_t *zs;          /* combinations with zero sum (they occur in class 0 only) */
    size_t nzs, capzs;
    uint64_t emitted;
    char pad_back[128];
} ctx_t;

static unsigned P, RHO, NC, LIMBS, TD, PV, WMAX, ASZ, ASTORE, KW, NTHREADS = 1;
static int EARLY;
static unsigned INV[8];
static uint64_t ADDC;
static const uint64_t HI8 = 0x8888888888888888ULL, SEV = 0x7777777777777777ULL;
static uint32_t PMASK, P4;
static uint8_t *DIG;       /* DIG[c * RHO + t]: plain digits of column c */
static unsigned *LABEL;    /* 1-indexed label of column c */
static vec *SC;            /* SC[(a - 1) * NC + c] = a * column c, a = 1 .. P-1 */
static uint16_t TAB16[65536];   /* four digits (16 bits) to their base-p value */
static uint16_t TAB12[4096];    /* three digits (12 bits) to their base-p value; small enough to stay in L1 */
static struct { uint8_t limb, shift, word; uint16_t mask; uint64_t mult; } PLAN[24];
static unsigned NPLAN;

static uint32_t *PREFNIB;  /* digits of prefix value q, 4 bits each */
static uint32_t *CLSREP;   /* prefix value of the representative of each class; class 0 is the zero prefix */
static unsigned NCLS;

static uint32_t *G1S;      /* group starts for single columns with coefficient */
static uint16_t *G1I;
static uint8_t *G1A;
static uint32_t *G2S;      /* group starts for pairs with two coefficients */
static uint16_t *G2I, *G2J;
static uint8_t *G2A;
static uint64_t *G2L, *G2D;
static size_t E1, E2;

static pthread_mutex_t MU = PTHREAD_MUTEX_INITIALIZER;
static unsigned NEXT_CLS;
static atomic_uint STOP_CLS;
static size_t MAXREC = 4000000;
static double T_START;
static unsigned PROGRESS_STEP;   /* report on stderr every this many classes (0: never) */

static void die(int code, const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    fprintf(stderr, "engine_hash: fatal: ");
    vfprintf(stderr, fmt, ap);
    fprintf(stderr, "\n");
    va_end(ap);
    fflush(stderr);
    exit(code);
}

static void *xcalloc(size_t n, size_t sz)
{
    void *q = calloc(n ? n : 1, sz);
    if (!q) die(12, "out of memory (%zu x %zu bytes)", n, sz);
    return q;
}

static double now(void)
{
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) return 0.0;
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* ------------------------------------------------------------------ digit vectors */

static inline vec vadd(const vec *a, const vec *b)
{
    vec r;
    for (unsigned q = 0; q < MAXL; q++) r.l[q] = 0;
    for (unsigned q = 0; q < LIMBS; q++) {
        uint64_t t = a->l[q] + b->l[q];
        uint64_t m = ((t + ADDC) & HI8) >> 3;
        r.l[q] = t - m * P;
    }
    return r;
}

static inline uint32_t add32(uint32_t a, uint32_t b)
{
    uint32_t t = a + b;
    uint32_t m = ((t + (uint32_t)ADDC) & (uint32_t)HI8) >> 3;
    return t - m * P;
}

static inline uint32_t neg32(uint32_t a)
{
    uint32_t nz = ((a + (uint32_t)SEV) & (uint32_t)HI8) >> 3;
    return nz * P - a;
}

static vec vmulc(const vec *a, unsigned c)
{
    vec r = *a;
    for (unsigned i = 1; i < c; i++) r = vadd(&r, a);
    return r;
}

static inline int vzero(const vec *a)
{
    uint64_t o = 0;
    for (unsigned q = 0; q < LIMBS; q++) o |= a->l[q];
    return o == 0;
}

static unsigned lead_digit(const vec *a)
{
    for (unsigned q = 0; q < LIMBS; q++) {
        uint64_t x = a->l[q];
        if (x) {
            while (!(x & 15u)) x >>= 4;
            return (unsigned)(x & 15u);
        }
    }
    return 0;
}

static inline unsigned pvidx(uint32_t nib)
{
    return (unsigned)TAB16[nib & 0xFFFFu] + P4 * (unsigned)TAB16[nib >> 16];
}

static inline void pack(const vec *a, uint64_t key[2])
{
    key[0] = 0;
    key[1] = 0;
    for (unsigned q = 0; q < NPLAN; q++) {
        uint64_t x = (a->l[PLAN[q].limb] >> PLAN[q].shift) & PLAN[q].mask;
        key[PLAN[q].word] += (uint64_t)TAB12[x] * PLAN[q].mult;
    }
}

static inline uint64_t mix(uint64_t x)
{
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}

/* ------------------------------------------------------------------ combination descriptors */
/* bits 0-2: size; entry e at bit 3 + 13 e: 10 bits column, 3 bits coefficient */

static inline uint64_t enc(unsigned e, unsigned col, unsigned co)
{
    return ((uint64_t)col | ((uint64_t)co << 10)) << (3u + 13u * e);
}

static unsigned dec(uint64_t d, unsigned *cols, unsigned *cos)
{
    unsigned s = (unsigned)(d & 7u);
    for (unsigned e = 0; e < s; e++) {
        uint64_t x = d >> (3u + 13u * e);
        cols[e] = (unsigned)(x & 1023u);
        cos[e] = (unsigned)((x >> 10) & 7u);
    }
    return s;
}

/* ------------------------------------------------------------------ words */

static int rec_cmp(const void *x, const void *y)
{
    const rec *a = x, *b = y;
    if (a->cls != b->cls) return a->cls < b->cls ? -1 : 1;
    if (a->w != b->w) return a->w < b->w ? -1 : 1;
    for (unsigned i = 0; i < a->w; i++)
        if (a->col[i] != b->col[i]) return a->col[i] < b->col[i] ? -1 : 1;
    for (unsigned i = 0; i < a->w; i++)
        if (a->co[i] != b->co[i]) return a->co[i] < b->co[i] ? -1 : 1;
    return 0;
}

static size_t rec_unique(rec *a, size_t n)
{
    if (n < 2) return n;
    qsort(a, n, sizeof(rec), rec_cmp);
    size_t u = 1;
    for (size_t x = 1; x < n; x++)
        if (rec_cmp(&a[u - 1], &a[x]) != 0) a[u++] = a[x];
    return u;
}

static void rec_push(ctx_t *c, const rec *r)
{
    if (c->nrec == c->caprec) {
        size_t nc = c->caprec ? 2 * c->caprec : 1024;
        if (nc > MAXREC) {   /* the same word is found from several splits: drop repeats first */
            c->nrec = rec_unique(c->recs, c->nrec);
            nc = MAXREC;
            if (2 * c->nrec > nc) die(4, "more than %zu distinct word records in one thread; lower the weight bound or use --early", MAXREC / 2);
        }
        if (nc > c->caprec) {
            rec *nr = realloc(c->recs, nc * sizeof(rec));
            if (!nr) die(12, "out of memory (records)");
            c->recs = nr;
            c->caprec = nc;
        }
    }
    c->recs[c->nrec++] = *r;
}

static void add_word(ctx_t *c, uint32_t cls, unsigned nt, const unsigned *cols, const unsigned *cos)
{
    unsigned mc[2 * MAXTERMS], mv[2 * MAXTERMS], m = 0;
    for (unsigned x = 0; x < nt; x++) {
        unsigned y;
        for (y = 0; y < m; y++)
            if (mc[y] == cols[x]) break;
        if (y == m) { mc[m] = cols[x]; mv[m] = cos[x] % P; m++; }
        else mv[y] = (mv[y] + cos[x]) % P;
    }
    unsigned k = 0;
    for (unsigned x = 0; x < m; x++)
        if (mv[x]) { mc[k] = mc[x]; mv[k] = mv[x]; k++; }
    m = k;
    if (m == 0) die(70, "internal: two equal combinations were matched");
    for (unsigned x = 1; x < m; x++) {
        unsigned tc = mc[x], tv = mv[x], y = x;
        while (y > 0 && mc[y - 1] > tc) { mc[y] = mc[y - 1]; mv[y] = mv[y - 1]; y--; }
        mc[y] = tc;
        mv[y] = tv;
    }
    unsigned iv = INV[mv[0]];
    for (unsigned x = 0; x < m; x++) mv[x] = (mv[x] * iv) % P;
    for (unsigned t = 0; t < RHO; t++) {
        unsigned s = 0;
        for (unsigned x = 0; x < m; x++) s += mv[x] * DIG[(size_t)mc[x] * RHO + t];
        if (s % P) die(71, "internal: a candidate word failed the digit-by-digit check");
    }
    if (m > WMAX || m > MAXTERMS) return;
    rec r;
    memset(&r, 0, sizeof r);
    r.cls = cls;
    r.w = (uint8_t)m;
    for (unsigned x = 0; x < m && x < MAXTERMS; x++) { r.col[x] = (uint16_t)mc[x]; r.co[x] = (uint8_t)mv[x]; }
    rec_push(c, &r);
}

static void plain_sum(unsigned n, const unsigned *cols, const unsigned *cos, unsigned *out)
{
    for (unsigned t = 0; t < RHO; t++) {
        unsigned s = 0;
        for (unsigned x = 0; x < n; x++) s += cos[x] * DIG[(size_t)cols[x] * RHO + t];
        out[t] = s % P;
    }
}

static void match(ctx_t *c, uint32_t cls, uint64_t da, uint64_t db)
{
    unsigned ca[MAXTERMS], va[MAXTERMS], cb[MAXTERMS], vb[MAXTERMS], sa[MAXRHO], sb[MAXRHO];
    unsigned na = dec(da, ca, va), nb = dec(db, cb, vb);
    plain_sum(na, ca, va, sa);
    plain_sum(nb, cb, vb, sb);
    unsigned lam = 0;
    for (unsigned t = 0; t < RHO; t++)
        if (sb[t]) { lam = (sa[t] * INV[sb[t]]) % P; break; }
    if (!lam) die(72, "internal: stored combination with zero sum or mismatched leading digit");
    for (unsigned t = 0; t < RHO; t++)
        if (sa[t] != (lam * sb[t]) % P) die(73, "internal: equal keys but sums are not proportional");
    unsigned cols[2 * MAXTERMS], cos[2 * MAXTERMS], n = 0;
    for (unsigned x = 0; x < na; x++) { cols[n] = ca[x]; cos[n] = va[x]; n++; }
    for (unsigned x = 0; x < nb; x++) { cols[n] = cb[x]; cos[n] = (P - (lam * vb[x]) % P) % P; n++; }
    add_word(c, cls, n, cols, cos);
}

#define MAXZERO 4096u

/* A combination with zero sum is a word by itself.  It has no key, so it is kept in a list;
   zero_pairs() later forms the words that split only into two such combinations. */
static void combo_word(ctx_t *c, uint32_t cls, uint64_t d)
{
    unsigned cols[MAXTERMS], cos[MAXTERMS];
    unsigned n = dec(d, cols, cos);
    add_word(c, cls, n, cols, cos);
    if (c->nzs == c->capzs) {
        size_t nc = c->capzs ? 2 * c->capzs : 64;
        if (nc > MAXZERO) die(4, "more than %u zero-sum combinations; lower the weight bound", MAXZERO);
        uint64_t *nz = realloc(c->zs, nc * sizeof(uint64_t));
        if (!nz) die(12, "out of memory (zero sums)");
        c->zs = nz;
        c->capzs = nc;
    }
    c->zs[c->nzs++] = d;
}

static void zero_pairs(ctx_t *c, uint32_t cls)
{
    unsigned ca[MAXTERMS], va[MAXTERMS], cb[MAXTERMS], vb[MAXTERMS], cols[2 * MAXTERMS], cos[2 * MAXTERMS];
    for (size_t x = 0; x < c->nzs; x++)
        for (size_t y = x + 1; y < c->nzs; y++) {
            unsigned na = dec(c->zs[x], ca, va), nb = dec(c->zs[y], cb, vb);
            if (na + nb > WMAX) continue;
            for (unsigned lam = 1; lam < P; lam++) {
                unsigned n = 0;
                for (unsigned i = 0; i < na; i++) { cols[n] = ca[i]; cos[n] = va[i]; n++; }
                for (unsigned i = 0; i < nb; i++) { cols[n] = cb[i]; cos[n] = (lam * vb[i]) % P; n++; }
                add_word(c, cls, n, cols, cos);
            }
        }
    c->nzs = 0;
}

/* ------------------------------------------------------------------ exact-key table */

static void tab_alloc(table *T, uint64_t cap)
{
    T->cap = cap;
    T->mask = cap - 1;
    T->cnt = 0;
    T->fp = xcalloc(cap, sizeof(uint16_t));
    T->k0 = xcalloc(cap, sizeof(uint64_t));
    T->k1 = KW == 2 ? xcalloc(cap, sizeof(uint64_t)) : NULL;
    T->ds = xcalloc(cap, sizeof(uint64_t));
}

static void tab_free(table *T)
{
    free(T->fp);
    free(T->k0);
    free(T->k1);
    free(T->ds);
}

static void tab_clear(table *T)
{
    memset(T->fp, 0, T->cap * sizeof(uint16_t));
    T->cnt = 0;
}

static void tab_raw_insert(table *T, uint64_t a0, uint64_t a1, uint64_t d)
{
    uint64_t h = mix(a0 + a1 * 0x9E3779B97F4A7C15ULL);
    uint64_t slot = h & T->mask;
    while (T->fp[slot]) slot = (slot + 1) & T->mask;
    T->fp[slot] = (uint16_t)((h >> 48) | 1u);
    T->k0[slot] = a0;
    if (KW == 2) T->k1[slot] = a1;
    T->ds[slot] = d;
    T->cnt++;
}

static void tab_grow(table *T)
{
    table N;
    tab_alloc(&N, T->cap * 2);
    for (uint64_t s = 0; s < T->cap; s++)
        if (T->fp[s]) tab_raw_insert(&N, T->k0[s], KW == 2 ? T->k1[s] : 0, T->ds[s]);
    tab_free(T);
    *T = N;
}

static inline void tab_put(ctx_t *c, uint32_t cls, const uint64_t key[2], uint64_t desc, unsigned s)
{
    table *T = &c->T;
    uint64_t h = mix(key[0] + key[1] * 0x9E3779B97F4A7C15ULL);
    uint64_t slot = h & T->mask;
    uint16_t f = (uint16_t)((h >> 48) | 1u);
    for (;;) {
        uint16_t g = T->fp[slot];
        if (!g) break;
        if (g == f && T->k0[slot] == key[0] && (KW == 1 || T->k1[slot] == key[1])) {
            uint64_t od = T->ds[slot];
            if ((unsigned)(od & 7u) + s <= WMAX) match(c, cls, od, desc);
        }
        slot = (slot + 1) & T->mask;
    }
    if (s <= ASTORE) {
        T->fp[slot] = f;
        T->k0[slot] = key[0];
        if (KW == 2) T->k1[slot] = key[1];
        T->ds[slot] = desc;
        if (++T->cnt * 2 > T->cap) tab_grow(T);
    }
}

/* nonzero class: the sum already has first nonzero digit 1 */
static inline void emit_nz(ctx_t *c, uint32_t cls, const vec *w, uint64_t desc, unsigned s)
{
    uint64_t key[2];
    pack(w, key);
    c->emitted++;
    tab_put(c, cls, key, desc, s);
}

/* zero class: the first TD digits vanish; scale by the inverse of the first nonzero digit */
static void emit_z(ctx_t *c, uint32_t cls, const vec *w, uint64_t desc, unsigned s)
{
    c->emitted++;
    if (vzero(w)) { combo_word(c, cls, desc); return; }
    unsigned ld = lead_digit(w);
    vec n = vmulc(w, INV[ld]);
    uint64_t key[2];
    pack(&n, key);
    tab_put(c, cls, key, desc, s);
}

static inline size_t lb16(const uint16_t *a, size_t lo, size_t hi, unsigned bound)
{   /* first index in [lo, hi) with a[index] > bound */
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (a[mid] > bound) hi = mid; else lo = mid + 1;
    }
    return lo;
}

static inline vec g2vec(size_t e)
{
    vec v;
    for (unsigned q = 0; q < MAXL; q++) v.l[q] = 0;
    for (unsigned q = 0; q < LIMBS; q++) v.l[q] = G2L[e * LIMBS + q];
    return v;
}

static void process_class(ctx_t *c, uint32_t cls)
{
    const int zc = (cls == 0);
    const unsigned r = CLSREP[cls];
    const uint32_t rn = PREFNIB[r];
    for (unsigned q = 0; q < PV; q++) c->tgt[q] = pvidx(add32(rn, neg32(PREFNIB[q])));
    tab_clear(&c->T);

    /* size 1 */
    for (size_t o = G1S[r]; o < G1S[r + 1]; o++) {
        unsigned a = G1A[o], i = G1I[o];
        const vec *w = &SC[(size_t)(a - 1) * NC + i];
        if (zc) { if (a == 1) emit_z(c, cls, w, 1u | enc(0, i, a), 1); }
        else emit_nz(c, cls, w, 1u | enc(0, i, a), 1);
    }
    /* size 2: single + single */
    if (ASZ >= 2)
        for (unsigned q = 0; q < PV; q++) {
            size_t s0 = G1S[q], s1 = G1S[q + 1], t0 = G1S[c->tgt[q]], t1 = G1S[c->tgt[q] + 1];
            if (s0 == s1 || t0 == t1) continue;
            for (size_t o = s0; o < s1; o++) {
                unsigned a = G1A[o], i = G1I[o];
                if (zc && a != 1) continue;
                const vec *u = &SC[(size_t)(a - 1) * NC + i];
                uint64_t d0 = 2u | enc(0, i, a);
                for (size_t e = lb16(G1I, t0, t1, i); e < t1; e++) {
                    vec w = vadd(u, &SC[(size_t)(G1A[e] - 1) * NC + G1I[e]]);
                    uint64_t d = d0 | enc(1, G1I[e], G1A[e]);
                    if (zc) emit_z(c, cls, &w, d, 2); else emit_nz(c, cls, &w, d, 2);
                }
            }
        }
    /* size 3: pair + single */
    if (ASZ >= 3)
        for (unsigned q = 0; q < PV; q++) {
            size_t s0 = G2S[q], s1 = G2S[q + 1], t0 = G1S[c->tgt[q]], t1 = G1S[c->tgt[q] + 1];
            if (s0 == s1 || t0 == t1) continue;
            if (EARLY && cls > atomic_load(&STOP_CLS)) return;
            for (size_t o = s0; o < s1; o++) {
                if (zc && (G2A[o] & 15u) != 1) continue;
                vec u = g2vec(o);
                uint64_t d0 = 3u | G2D[o];
                for (size_t e = lb16(G1I, t0, t1, G2J[o]); e < t1; e++) {
                    vec w = vadd(&u, &SC[(size_t)(G1A[e] - 1) * NC + G1I[e]]);
                    uint64_t d = d0 | enc(2, G1I[e], G1A[e]);
                    if (zc) emit_z(c, cls, &w, d, 3); else emit_nz(c, cls, &w, d, 3);
                }
            }
        }
    /* size 4: pair + pair */
    if (ASZ >= 4)
        for (unsigned q = 0; q < PV; q++) {
            size_t s0 = G2S[q], s1 = G2S[q + 1], t0 = G2S[c->tgt[q]], t1 = G2S[c->tgt[q] + 1];
            if (s0 == s1 || t0 == t1) continue;
            if (EARLY && cls > atomic_load(&STOP_CLS)) return;
            for (size_t o = s0; o < s1; o++) {
                if (zc && (G2A[o] & 15u) != 1) continue;
                vec u = g2vec(o);
                uint64_t d0 = 4u | G2D[o];
                for (size_t e = lb16(G2I, t0, t1, G2J[o]); e < t1; e++) {
                    vec v = g2vec(e);
                    vec w = vadd(&u, &v);
                    uint64_t d = d0 | (G2D[e] << 26);
                    if (zc) emit_z(c, cls, &w, d, 4); else emit_nz(c, cls, &w, d, 4);
                }
            }
        }
    if (zc) zero_pairs(c, cls);
}

static void *worker(void *arg)
{
    ctx_t *c = arg;
    for (;;) {
        if (pthread_mutex_lock(&MU) != 0) { c->status = 1; return NULL; }
        unsigned cls = NEXT_CLS;
        int take = cls < NCLS && !(EARLY && cls > atomic_load(&STOP_CLS));
        if (take) NEXT_CLS++;
        if (pthread_mutex_unlock(&MU) != 0) { c->status = 1; return NULL; }
        if (!take) break;
        if (PROGRESS_STEP && cls && cls % PROGRESS_STEP == 0)
            fprintf(stderr, "engine_hash: progress class %u of %u, %.0f s\n", cls, NCLS, now() - T_START);
        size_t before = c->nrec;
        process_class(c, cls);
        if (EARLY && c->nrec > before) {
            unsigned cur = atomic_load(&STOP_CLS);
            while (cls < cur && !atomic_compare_exchange_weak(&STOP_CLS, &cur, cls)) { }
        }
    }
    c->status = 0;
    return NULL;
}

/* ------------------------------------------------------------------ input */

static unsigned ipow(unsigned b, unsigned e)
{
    unsigned r = 1;
    for (unsigned i = 0; i < e; i++) {
        if (r > 0xFFFFFFFFu / b) die(2, "parameter overflow");
        r *= b;
    }
    return r;
}

static unsigned next_uint(FILE *f, const char *what)
{
    unsigned long v;
    if (fscanf(f, "%lu", &v) != 1) die(2, "bad input: expected %s", what);
    if (v > 100000000ul) die(2, "bad input: %s out of range", what);
    return (unsigned)v;
}

/* Reads the job; fills P, RHO, NC, DIG, LABEL.  Returns 0, or 1 if the puncture set is rank deficient. */
static int load_job(const char *path)
{
    FILE *f = fopen(path, "r");
    if (!f) die(2, "cannot open %s", path);
    char tag[16];
    if (fscanf(f, "%15s", tag) != 1) die(2, "bad input: empty job");
    if (!strcmp(tag, "MAT")) {
        P = next_uint(f, "p");
        RHO = next_uint(f, "rows");
        NC = next_uint(f, "columns");
        if (P != 3 && P != 5 && P != 7) die(2, "p must be 3, 5 or 7");
        if (RHO < 1 || RHO > MAXRHO || NC < 1 || NC > MAXN) die(2, "matrix size out of range");
        DIG = xcalloc((size_t)NC * RHO, 1);
        LABEL = xcalloc(NC, sizeof(unsigned));
        for (unsigned t = 0; t < RHO; t++)
            for (unsigned c = 0; c < NC; c++) {
                unsigned v = next_uint(f, "matrix entry");
                if (v >= P) die(2, "matrix entry not reduced modulo p");
                DIG[(size_t)c * RHO + t] = (uint8_t)v;
            }
        for (unsigned c = 0; c < NC; c++) LABEL[c] = c + 1;
        printf("input matrix p=%u rows=%u columns=%u\n", P, RHO, NC);
        fclose(f);
        return 0;
    }
    if (strcmp(tag, "RM")) die(2, "bad input: unknown job type");
    P = next_uint(f, "p");
    unsigned m = next_uint(f, "m"), r = next_uint(f, "r");
    if (P != 3 && P != 5 && P != 7) die(2, "p must be 3, 5 or 7");
    if (m < 1 || m > 7) die(2, "m out of range");
    unsigned N = ipow(P, m);
    if (N > 4096) die(2, "p^m too large");
    if (fscanf(f, "%15s", tag) != 1 || strcmp(tag, "S")) die(2, "bad input: expected S");
    unsigned k = next_uint(f, "k");
    if (k >= N) die(2, "too many punctures");
    unsigned char *inS = xcalloc(N, 1);
    unsigned *S = xcalloc(k, sizeof(unsigned));
    for (unsigned x = 0; x < k; x++) {
        unsigned v = next_uint(f, "puncture column");
        if (v < 1 || v > N) die(2, "puncture column out of range");
        if (inS[v - 1]) die(2, "repeated puncture column");
        inS[v - 1] = 1;
        S[x] = v - 1;
    }
    fclose(f);
    /* monomials of total degree <= r with exponents <= p - 1 */
    unsigned D = 0;
    unsigned *mono = xcalloc(N, sizeof(unsigned));
    for (unsigned e = 0; e < N; e++) {
        unsigned s = 0, x = e;
        for (unsigned i = 0; i < m; i++) { s += x % P; x /= P; }
        if (s <= r) mono[D++] = e;
    }
    uint8_t *H = xcalloc((size_t)D * N, 1);
    for (unsigned a = 0; a < D; a++)
        for (unsigned c = 0; c < N; c++) {
            unsigned e = mono[a], x = c, v = 1;
            for (unsigned i = 0; i < m; i++) {
                unsigned xi = x % P, ei = e % P;
                for (unsigned j = 0; j < ei; j++) v = (v * xi) % P;
                x /= P;
                e /= P;
            }
            H[(size_t)a * N + c] = (uint8_t)v;
        }
    unsigned inv[8] = {0};
    for (unsigned a = 1; a < P; a++)
        for (unsigned b = 1; b < P; b++)
            if ((a * b) % P == 1) inv[a] = b;
    unsigned rk = 0;
    for (unsigned x = 0; x < k; x++) {
        unsigned s = S[x], piv = D;
        for (unsigned a = rk; a < D; a++)
            if (H[(size_t)a * N + s]) { piv = a; break; }
        if (piv == D) continue;
        if (piv != rk)
            for (unsigned c = 0; c < N; c++) {
                uint8_t t = H[(size_t)rk * N + c];
                H[(size_t)rk * N + c] = H[(size_t)piv * N + c];
                H[(size_t)piv * N + c] = t;
            }
        unsigned iv = inv[H[(size_t)rk * N + s]];
        for (unsigned c = 0; c < N; c++) H[(size_t)rk * N + c] = (uint8_t)((H[(size_t)rk * N + c] * iv) % P);
        for (unsigned a = 0; a < D; a++) {
            unsigned fac = H[(size_t)a * N + s];
            if (a == rk || !fac) continue;
            for (unsigned c = 0; c < N; c++)
                H[(size_t)a * N + c] = (uint8_t)((H[(size_t)a * N + c] + (P - fac) * H[(size_t)rk * N + c]) % P);
        }
        rk++;
    }
    printf("input rm p=%u m=%u r=%u N=%u dim=%u k=%u rank_S=%u\n", P, m, r, N, D, k, rk);
    if (rk != k) { free(H); free(mono); free(S); free(inS); return 1; }
    RHO = D - k;
    NC = N - k;
    if (RHO < 1 || RHO > MAXRHO || NC > MAXN) die(2, "shortened matrix size out of range (rows %u, columns %u)", RHO, NC);
    DIG = xcalloc((size_t)NC * RHO, 1);
    LABEL = xcalloc(NC, sizeof(unsigned));
    unsigned cc = 0;
    for (unsigned c = 0; c < N; c++) {
        if (inS[c]) {
            for (unsigned t = 0; t < RHO; t++)
                if (H[(size_t)(k + t) * N + c]) die(74, "internal: shortened row is nonzero on a puncture");
            continue;
        }
        for (unsigned t = 0; t < RHO; t++) DIG[(size_t)cc * RHO + t] = H[(size_t)(k + t) * N + c];
        LABEL[cc++] = c + 1;
    }
    free(H);
    free(mono);
    free(S);
    free(inS);
    return 0;
}

/* ------------------------------------------------------------------ setup */

static double combos(unsigned n, unsigned s)
{   /* number of projective combinations of size s */
    double c = 1.0;
    for (unsigned i = 0; i < s; i++) c = c * (double)(n - i) / (double)(i + 1);
    for (unsigned i = 1; i < s; i++) c *= (double)(P - 1);
    return c;
}

static void setup(int td_arg)
{
    for (unsigned a = 1; a < P; a++)
        for (unsigned b = 1; b < P; b++)
            if ((a * b) % P == 1) INV[a] = b;
    ADDC = (uint64_t)(8u - P) * 0x1111111111111111ULL;
    LIMBS = (RHO + 15u) / 16u;
    P4 = P * P * P * P;
    for (unsigned x = 0; x < 65536u; x++) {
        unsigned d0 = x & 15u, d1 = (x >> 4) & 15u, d2 = (x >> 8) & 15u, d3 = x >> 12;
        TAB16[x] = (d0 < P && d1 < P && d2 < P && d3 < P) ? (uint16_t)(d0 + P * (d1 + P * (d2 + P * d3))) : 0xFFFFu;
    }
    /* digits per 64-bit key word */
    unsigned dmax = 0;
    {
        uint64_t v = 1;
        while (v <= UINT64_MAX / P) { v *= P; dmax++; }
    }
    KW = RHO <= dmax ? 1 : 2;
    if (RHO > 2 * dmax) die(2, "too many rows for two key words");
    for (unsigned x = 0; x < 4096u; x++) {
        unsigned d0 = x & 15u, d1 = (x >> 4) & 15u, d2 = x >> 8;
        TAB12[x] = (d0 < P && d1 < P && d2 < P) ? (uint16_t)(d0 + P * (d1 + P * d2)) : 0xFFFFu;
    }
    /* key plan: runs of at most three consecutive digits inside one limb and one key word */
    NPLAN = 0;
    for (unsigned d = 0; d < RHO;) {
        unsigned word = d < dmax ? 0 : 1;
        unsigned end = d + 3;
        if (end > RHO) end = RHO;
        if (word == 0 && end > dmax) end = dmax;
        if (end > (d / 16u + 1u) * 16u) end = (d / 16u + 1u) * 16u;
        uint64_t mult = 1;
        for (unsigned i = 0; i < d - (word ? dmax : 0); i++) mult *= P;
        if (NPLAN >= 24) die(75, "internal: key plan overflow");
        PLAN[NPLAN].limb = (uint8_t)(d / 16u);
        PLAN[NPLAN].shift = (uint8_t)(4u * (d % 16u));
        PLAN[NPLAN].mask = (uint16_t)((1u << (4u * (end - d))) - 1u);
        PLAN[NPLAN].word = (uint8_t)word;
        PLAN[NPLAN].mult = mult;
        NPLAN++;
        d = end;
    }
    /* scaled columns */
    SC = xcalloc((size_t)(P - 1) * NC, sizeof(vec));
    for (unsigned c = 0; c < NC; c++)
        for (unsigned a = 1; a < P; a++) {
            vec v;
            memset(&v, 0, sizeof v);
            for (unsigned t = 0; t < RHO; t++)
                v.l[t / 16u] |= (uint64_t)((a * DIG[(size_t)c * RHO + t]) % P) << (4u * (t % 16u));
            SC[(size_t)(a - 1) * NC + c] = v;
        }
    /* sizes */
    ASZ = (WMAX + 1) / 2;
    ASTORE = WMAX / 2;
    double store = 0.0;
    for (unsigned s = 1; s <= ASTORE; s++) store += combos(NC, s);
    /* classes: small enough for the table of one class to stay in cache, and numerous enough
       for the threads to share the work evenly */
    double work = combos(NC, ASZ);
    if (td_arg >= 0) TD = (unsigned)td_arg;
    else {
        TD = 0;
        while (TD < MAXT && TD < RHO) {
            double ncl = TD == 0 ? 1.0 : (double)ipow(P, TD) / (double)(P - 1);
            if (store / ncl <= 32768.0 && (work < 1e7 || ncl >= 64.0)) break;
            TD++;
        }
    }
    if (TD > MAXT || TD > RHO) die(2, "prefix length out of range");
    PV = ipow(P, TD);
    PMASK = TD == 0 ? 0u : (TD == 8 ? 0xFFFFFFFFu : ((1u << (4u * TD)) - 1u));
    PREFNIB = xcalloc(PV, sizeof(uint32_t));
    for (unsigned q = 0; q < PV; q++) {
        unsigned x = q;
        uint32_t nb = 0;
        for (unsigned i = 0; i < TD; i++) { nb |= (uint32_t)(x % P) << (4u * i); x /= P; }
        PREFNIB[q] = nb;
        if (pvidx(nb) != q) die(75, "internal: prefix index round trip");
    }
    CLSREP = xcalloc(PV + 1, sizeof(uint32_t));
    NCLS = 0;
    CLSREP[NCLS++] = 0;
    for (unsigned q = 1; q < PV; q++) {
        unsigned x = q;
        while (x % P == 0) x /= P;
        if (x % P == 1) CLSREP[NCLS++] = q;
    }
    /* groups of single columns */
    E1 = (size_t)NC * (P - 1);
    G1S = xcalloc((size_t)PV + 2, sizeof(uint32_t));
    G1I = xcalloc(E1, sizeof(uint16_t));
    G1A = xcalloc(E1, 1);
    for (unsigned c = 0; c < NC; c++)
        for (unsigned a = 1; a < P; a++) G1S[pvidx((uint32_t)(SC[(size_t)(a - 1) * NC + c].l[0] & PMASK)) + 1]++;
    for (unsigned q = 0; q < PV; q++) G1S[q + 1] += G1S[q];
    {
        uint32_t *fill = xcalloc(PV, sizeof(uint32_t));
        for (unsigned c = 0; c < NC; c++)
            for (unsigned a = 1; a < P; a++) {
                unsigned q = pvidx((uint32_t)(SC[(size_t)(a - 1) * NC + c].l[0] & PMASK));
                size_t pos = (size_t)G1S[q] + fill[q]++;
                G1I[pos] = (uint16_t)c;
                G1A[pos] = (uint8_t)a;
            }
        free(fill);
    }
    /* groups of pairs */
    if (ASZ >= 3) {
        E2 = (size_t)NC * (NC - 1) / 2 * (P - 1) * (P - 1);
        if (E2 > 0xFFFFFFF0u) die(2, "too many pairs");
        G2S = xcalloc((size_t)PV + 2, sizeof(uint32_t));
        G2I = xcalloc(E2, sizeof(uint16_t));
        G2J = xcalloc(E2, sizeof(uint16_t));
        G2A = xcalloc(E2, 1);
        G2L = xcalloc(E2 * LIMBS, sizeof(uint64_t));
        G2D = xcalloc(E2, sizeof(uint64_t));
        for (int pass = 0; pass < 2; pass++) {
            uint32_t *fill = pass ? xcalloc(PV, sizeof(uint32_t)) : NULL;
            for (unsigned i = 0; i < NC; i++)
                for (unsigned j = i + 1; j < NC; j++)
                    for (unsigned a = 1; a < P; a++)
                        for (unsigned b = 1; b < P; b++) {
                            vec u = vadd(&SC[(size_t)(a - 1) * NC + i], &SC[(size_t)(b - 1) * NC + j]);
                            unsigned q = pvidx((uint32_t)(u.l[0] & PMASK));
                            if (!pass) { G2S[q + 1]++; continue; }
                            size_t pos = (size_t)G2S[q] + fill[q]++;
                            G2I[pos] = (uint16_t)i;
                            G2J[pos] = (uint16_t)j;
                            G2A[pos] = (uint8_t)(a | (b << 4));
                            for (unsigned z = 0; z < LIMBS; z++) G2L[pos * LIMBS + z] = u.l[z];
                            G2D[pos] = enc(0, i, a) | enc(1, j, b);
                        }
            if (!pass)
                for (unsigned q = 0; q < PV; q++) G2S[q + 1] += G2S[q];
            free(fill);
        }
    }
    fprintf(stderr, "engine_hash: rows=%u columns=%u limbs=%u key_words=%u prefix_digits=%u classes=%u stored_per_class~%.0f\n",
            RHO, NC, LIMBS, KW, TD, NCLS, store * (double)(P - 1) / (double)PV);
}

int main(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "usage: engine_hash JOB MAXWEIGHT [--threads T] [--early] [--prefix-digits t] [--max-records n]\n");
        return 2;
    }
    char *end = NULL;
    unsigned long w = strtoul(argv[2], &end, 10);
    if (!end || *end || w < 1 || w > 8) die(2, "MAXWEIGHT must be 1..8");
    WMAX = (unsigned)w;
    int td_arg = -1;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "--early")) EARLY = 1;
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) {
            unsigned long t = strtoul(argv[++i], &end, 10);
            if (!end || *end || t < 1 || t > 64) die(2, "bad thread count");
            NTHREADS = (unsigned)t;
        } else if (!strcmp(argv[i], "--prefix-digits") && i + 1 < argc) {
            unsigned long t = strtoul(argv[++i], &end, 10);
            if (!end || *end || t > MAXT) die(2, "bad prefix length");
            td_arg = (int)t;
        } else if (!strcmp(argv[i], "--max-records") && i + 1 < argc) {
            unsigned long long t = strtoull(argv[++i], &end, 10);
            if (!end || *end || t < 16) die(2, "bad record cap");
            MAXREC = (size_t)t;
        } else die(2, "unknown argument %s", argv[i]);
    }
    double t0 = now();
    printf("engine hash-mitm 1\n");
    if (load_job(argv[1])) {
        printf("RESULT rank_deficient\n");
        return 0;
    }
    setup(td_arg);
    printf("matrix rows=%u columns=%u\n", RHO, NC);
    printf("max_weight %u mode %s\n", WMAX, EARLY ? "early" : "full");

    atomic_store(&STOP_CLS, NCLS);
    NEXT_CLS = 0;
    T_START = t0;
    PROGRESS_STEP = combos(NC, ASZ) > 2e9 ? (NCLS / 50u ? NCLS / 50u : 1u) : 0u;
    double store = 0.0;
    for (unsigned s = 1; s <= ASTORE; s++) store += combos(NC, s);
    double per = store * (double)(P - 1) / (double)PV;
    uint64_t cap = 1024;
    while ((double)cap < 3.0 * per && cap < (1ULL << 28)) cap <<= 1;
    ctx_t *ctx = xcalloc(NTHREADS, sizeof(ctx_t));
    int failed = 0;
    for (unsigned t = 0; t < NTHREADS; t++) {
        ctx[t].id = t;
        ctx[t].status = -1;
        tab_alloc(&ctx[t].T, cap);
        ctx[t].tgt = xcalloc(PV, sizeof(uint32_t));
    }
    for (unsigned t = 0; t < NTHREADS; t++) {
        int rc = pthread_create(&ctx[t].th, NULL, worker, &ctx[t]);
        if (rc != 0) {
            fprintf(stderr, "engine_hash: fatal: pthread_create failed for thread %u (error %d)\n", t, rc);
            failed = 1;
            atomic_store(&STOP_CLS, 0);
            if (pthread_mutex_lock(&MU) == 0) { NEXT_CLS = NCLS; pthread_mutex_unlock(&MU); }
            break;
        }
        ctx[t].started = 1;
    }
    for (unsigned t = 0; t < NTHREADS; t++) {
        if (!ctx[t].started) continue;
        if (pthread_join(ctx[t].th, NULL) != 0) failed = 1;
        if (ctx[t].status != 0) failed = 1;
    }
    if (failed) {
        fprintf(stderr, "engine_hash: fatal: worker failure, no result\n");
        return 3;
    }
    if (!EARLY && NEXT_CLS != NCLS) die(76, "internal: not every class was processed");

    size_t total = 0;
    uint64_t emitted = 0;
    for (unsigned t = 0; t < NTHREADS; t++) { total += ctx[t].nrec; emitted += ctx[t].emitted; }
    rec *all = xcalloc(total, sizeof(rec));
    size_t n = 0;
    unsigned stop = atomic_load(&STOP_CLS);
    for (unsigned t = 0; t < NTHREADS; t++)
        for (size_t x = 0; x < ctx[t].nrec; x++)
            if (!EARLY || ctx[t].recs[x].cls == stop) { all[n] = ctx[t].recs[x]; all[n].cls = 0; n++; }
    size_t u = rec_unique(all, n);
    unsigned long long cnt[9] = {0};
    unsigned minw = 0;
    for (size_t x = 0; x < u; x++) {
        cnt[all[x].w]++;
        if (!minw || all[x].w < minw) minw = all[x].w;
    }
    if (!EARLY)
        for (unsigned x = 1; x <= WMAX; x++) printf("A %u %llu\n", x, cnt[x] * (unsigned long long)(P - 1));
    for (size_t x = 0; x < u; x++) {
        printf("W %u", (unsigned)all[x].w);
        for (unsigned i = 0; i < all[x].w; i++) printf(" %u:%u", LABEL[all[x].col[i]], (unsigned)all[x].co[i]);
        printf("\n");
    }
    if (EARLY) {
        if (u) printf("RESULT early_word_found weight %u\n", minw);
        else printf("RESULT none_up_to %u\n", WMAX);
    } else {
        if (u) printf("RESULT min_weight %u\n", minw);
        else printf("RESULT none_up_to %u\n", WMAX);
    }
    fprintf(stderr, "engine_hash: combinations=%llu distinct_words=%zu seconds=%.2f threads=%u\n",
            (unsigned long long)emitted, u, now() - t0, NTHREADS);
    if (fflush(stdout) != 0) return 5;
    return 0;
}
