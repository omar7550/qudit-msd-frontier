/* Phase 5 Engine B (Radix-Sorted Exact Base-p Key MITM — ZERO hash tables, ZERO Bloom
 * filters) for exact certification of punctured Reed-Muller triorthogonal codes over F_p
 * (p in {3, 5, 7, 11, 13, 17, 19}), with optional AGL(m, p) orbit-reduction.
 *
 * Independently implemented (distinct from qudit_msd_phase5_engine_hash.c):
 *   - Monomial generation: reverse-degree, reverse-lexicographic order.
 *   - Shortening: left-kernel [H_S | I_dim] elimination + backward-pivot RREF.
 *   - Group invariance check: verifies every generator is a bijection on 0..N-1,
 *     maps S -> S and K -> K, preserves rowspace(G0) directly via backward-pivot RREF
 *     reduction of G0 * P_g, and computes G-orbits via iterative DFS with coverage check.
 *   - Normalization: scales vectors by the modular inverse of their LAST nonzero entry.
 *   - Matching: exact base-p 64-bit integer keys (3^40, 5^27, 7^22, 11^18, 13^17,
 *     17^15, 19^15 < 2^64, overflow-checked at init) sorted via radix/bucket sort +
 *     directory binary search (zero hash tables, zero Bloom filters).
 *   - Hardening: strict byte-level token reader (rejects CR, NUL, overflow, trailing junk),
 *     strict upfront CLI validation (rc = 1), fail-closed pthread_create EAGAIN handling
 *     joining already-created threads (rc = 3), finish_stdout() check (rc = 4).
 */
#define _DEFAULT_SOURCE
#include <errno.h>
#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>

#define MAX_N 7000
#define MAX_RHO 128
#define MAX_P 19
#define MAX_M 12
#define MAX_W_LIM 8
#define MAX_JOB_BYTES (64U * 1024U * 1024U)
#ifndef MAX_WORDS_STORE
#define MAX_WORDS_STORE 2000000
#endif
#ifndef MAX_SORT_W7_KEYS
#define MAX_SORT_W7_KEYS 2000000000ULL
#endif

static int IS_RM = 0;
static int P = 0, M_DIM = 0, R_DEG = 0;
static int N_FULL = 0, DIM_H = 0, K_PUNC = 0;
static int RHO = 0, N_COLS = 0;
static int INV_P[24];
static uint8_t MUL_MOD[24][24];
static int K_PACK = 0;
static uint64_t POW_P[48];

static int ORIG_LABEL[MAX_N];
static int COL_LABEL[MAX_N];
static int NUM_GENS = 0;
static int NUM_ORBITS = 0;
static int ORB_START[MAX_N];
static int ORB_SIZE[MAX_N];
static uint8_t IS_LEADER[MAX_N];

/* Raw G0 (RHO x N_COLS) and G1 (K_PUNC x N_COLS) in working column order */
static uint8_t *G0_RAW = NULL;
static uint8_t *G1_RAW = NULL;
/* Column-major pre-scaled byte layout: COL_SCALED[(c * P + a) * RHO + r] */
static uint8_t *COL_SCALED = NULL;

/* Specialized nibble-SWAR for p in {5, 7}, RHO <= 32, plus exact base-p 4-digit LUT */
static uint64_t NIB_C0[MAX_N][8], NIB_C1[MAX_N][8];
static uint64_t NIB_ADD_BIAS = 0;
static uint64_t NIB_PACK4[65536];

static _Atomic int STOP_FLAG = 0;
static int STOP_ON_FIRST = 0;

static inline int stop_requested(void) {
    return atomic_load_explicit(&STOP_FLAG, memory_order_relaxed);
}

static inline void request_stop(void) {
    atomic_store_explicit(&STOP_FLAG, 1, memory_order_relaxed);
}

static void fail_msg(int code, const char *msg) {
    fprintf(stderr, "engine_sort error: %s\n", msg);
    fflush(stderr);
    exit(code);
}

static void finish_stdout(void) {
    if (ferror(stdout) || fflush(stdout) != 0) {
        fprintf(stderr, "engine_sort fatal: stdout write error\n");
        fflush(stderr);
        exit(4);
    }
}

static int is_supported_prime(int p) {
    return p == 3 || p == 5 || p == 7 || p == 11 || p == 13 || p == 17 || p == 19;
}

static int modinv(int a, int p) {
    a %= p;
    if (a < 0) a += p;
    for (int x = 1; x < p; x++) {
        if ((a * x) % p == 1) return x;
    }
    return 0;
}

/* ------------------------------------------------------------------------- */
/* Strict token reader & overflow-safe integer parser                        */
/* ------------------------------------------------------------------------- */

static int parse_u64_strict(const char *s, uint64_t max_val, uint64_t *out) {
    if (!s || s[0] == '\0') return 0;
    uint64_t val = 0;
    for (const char *q = s; *q != '\0'; q++) {
        if (*q < '0' || *q > '9') return 0;
        uint64_t d = (uint64_t)(*q - '0');
        if (d > max_val || val > (max_val - d) / UINT64_C(10)) return 0;
        val = val * UINT64_C(10) + d;
    }
    *out = val;
    return 1;
}

typedef struct {
    char *buf;
    size_t len;
    size_t pos;
} TokReader;

static void reader_load(TokReader *tr, const char *path) {
    FILE *fp = fopen(path, "rb");
    if (!fp) fail_msg(2, "cannot open job file");
    size_t cap = 65536U;
    size_t len = 0;
    char *buf = (char *)malloc(cap + 1U);
    if (!buf) {
        fclose(fp);
        fail_msg(2, "OOM reading job file");
    }
    for (;;) {
        if (len == cap) {
            if (cap >= MAX_JOB_BYTES) {
                free(buf);
                fclose(fp);
                fail_msg(2, "job file exceeds MAX_JOB_BYTES");
            }
            size_t ncap = cap * 2U;
            if (ncap > MAX_JOB_BYTES) ncap = MAX_JOB_BYTES;
            char *nb = (char *)realloc(buf, ncap + 1U);
            if (!nb) {
                free(buf);
                fclose(fp);
                fail_msg(2, "OOM growing job buffer");
            }
            buf = nb;
            cap = ncap;
        }
        size_t got = fread(buf + len, 1U, cap - len, fp);
        len += got;
        if (got == 0U) {
            if (ferror(fp)) {
                free(buf);
                fclose(fp);
                fail_msg(2, "read error on job file");
            }
            break;
        }
    }
    fclose(fp);
    for (size_t i = 0; i < len; i++) {
        unsigned char ch = (unsigned char)buf[i];
        if (ch == '\0' || ch == '\r') {
            free(buf);
            fail_msg(2, "forbidden NUL or CR byte in job file");
        }
        if (ch != ' ' && ch != '\t' && ch != '\n' && (ch < 33U || ch > 126U)) {
            free(buf);
            fail_msg(2, "non-ASCII or control character in job file");
        }
    }
    buf[len] = '\0';
    tr->buf = buf;
    tr->len = len;
    tr->pos = 0;
}

static void reader_free(TokReader *tr) {
    free(tr->buf);
    tr->buf = NULL;
    tr->len = 0;
    tr->pos = 0;
}

static int reader_next_tok(TokReader *tr, char *dst, size_t dst_cap) {
    while (tr->pos < tr->len) {
        char c = tr->buf[tr->pos];
        if (c == ' ' || c == '\t' || c == '\n') tr->pos++;
        else break;
    }
    if (tr->pos >= tr->len) return 0;
    size_t n = 0;
    while (tr->pos < tr->len) {
        char c = tr->buf[tr->pos];
        if (c == ' ' || c == '\t' || c == '\n') break;
        if (n + 1U >= dst_cap) fail_msg(2, "token exceeds buffer length");
        dst[n++] = c;
        tr->pos++;
    }
    dst[n] = '\0';
    return 1;
}

static int reader_next_int(TokReader *tr, uint64_t min_v, uint64_t max_v, const char *err) {
    char tok[64];
    uint64_t val = 0;
    if (!reader_next_tok(tr, tok, sizeof(tok))) fail_msg(2, err);
    if (!parse_u64_strict(tok, max_v, &val) || val < min_v) fail_msg(2, err);
    return (int)val;
}

static void spawn_threads(pthread_t *th, int nthreads, void *(*fn)(void *), void *args, size_t arg_stride) {
    int created = 0;
    for (int t = 0; t < nthreads; t++) {
        int rc = pthread_create(&th[t], NULL, fn, (char *)args + (size_t)t * arg_stride);
        if (rc != 0) {
            request_stop();
            for (int j = 0; j < created; j++) {
                (void)pthread_join(th[j], NULL);
            }
            fprintf(stderr, "engine_sort fatal: pthread_create failed (rc=%d, errno=%d)\n", rc, errno);
            fflush(stderr);
            exit(3);
        }
        created++;
    }
    for (int t = 0; t < nthreads; t++) {
        int rc = pthread_join(th[t], NULL);
        if (rc != 0) {
            fprintf(stderr, "engine_sort fatal: pthread_join failed (rc=%d)\n", rc);
            fflush(stderr);
            exit(3);
        }
    }
}

static void init_pack_tables(void) {
    int cap_k = 0;
    if (P == 3) cap_k = 40;
    else if (P == 5) cap_k = 27;
    else if (P == 7) cap_k = 22;
    else if (P == 11) cap_k = 18;
    else if (P == 13) cap_k = 17;
    else if (P == 17) cap_k = 15;
    else if (P == 19) cap_k = 15;
    else fail_msg(2, "unsupported prime for base-p packing");

    K_PACK = (RHO < cap_k) ? RHO : cap_k;

    POW_P[0] = 1ULL;
    for (int i = 1; i <= K_PACK; i++) {
        if (POW_P[i - 1] > UINT64_MAX / (uint64_t)P) {
            fail_msg(2, "base-p pack power overflow");
        }
        POW_P[i] = POW_P[i - 1] * (uint64_t)P;
    }

    for (int a = 0; a < P; a++) {
        for (int b = 0; b < P; b++) {
            MUL_MOD[a][b] = (uint8_t)((a * b) % P);
        }
    }

    if (P == 5 || P == 7) {
        uint64_t pp = (uint64_t)P;
        for (uint32_t mask = 0; mask < 65536U; mask++) {
            uint64_t d0 = mask & 0xFU;
            uint64_t d1 = (mask >> 4) & 0xFU;
            uint64_t d2 = (mask >> 8) & 0xFU;
            uint64_t d3 = (mask >> 12) & 0xFU;
            if (d0 < pp && d1 < pp && d2 < pp && d3 < pp) {
                NIB_PACK4[mask] = d0 + d1 * pp + d2 * pp * pp + d3 * pp * pp * pp;
            } else {
                NIB_PACK4[mask] = 0;
            }
        }
    }
}

/* ------------------------------------------------------------------------- */
/* Reverse-degree RM construction, left-kernel shortening, backward RREF     */
/* ------------------------------------------------------------------------- */

static int count_monomials(int p, int m, int r) {
    int exp_v[MAX_M] = {0}, cnt = 0;
    for (;;) {
        int sum = 0;
        for (int i = 0; i < m; i++) sum += exp_v[i];
        if (sum <= r) cnt++;
        int pos = m - 1;
        while (pos >= 0 && exp_v[pos] == p - 1) {
            exp_v[pos] = 0;
            pos--;
        }
        if (pos < 0) break;
        exp_v[pos]++;
    }
    return cnt;
}

typedef struct {
    int deg;
    int e[MAX_M];
} Monom;

static int M_CMP_DIM = 0;
static int cmp_monom_revdeg(const void *pa, const void *pb) {
    const Monom *a = (const Monom *)pa, *b = (const Monom *)pb;
    if (a->deg != b->deg) return b->deg - a->deg;
    for (int i = M_CMP_DIM - 1; i >= 0; i--) {
        if (a->e[i] != b->e[i]) return b->e[i] - a->e[i];
    }
    return 0;
}

static uint8_t *build_rm_revdeg(int p, int m, int r, int *out_dim, int *out_n) {
    if (m < 1 || m > MAX_M) fail_msg(2, "m out of range");
    if (r < 0 || r > m * (p - 1)) fail_msg(2, "r out of range");
    int n = 1;
    for (int i = 0; i < m; i++) {
        if (n > MAX_N / p) fail_msg(2, "p^m exceeds MAX_N");
        n *= p;
    }
    int dim = count_monomials(p, m, r);
    Monom *mons = (Monom *)malloc((size_t)dim * sizeof(Monom));
    if (!mons) fail_msg(2, "OOM mons");
    int exp_v[MAX_M] = {0}, cnt = 0;
    for (;;) {
        int sum = 0;
        for (int i = 0; i < m; i++) sum += exp_v[i];
        if (sum <= r) {
            mons[cnt].deg = sum;
            for (int i = 0; i < m; i++) mons[cnt].e[i] = exp_v[i];
            cnt++;
        }
        int pos = m - 1;
        while (pos >= 0 && exp_v[pos] == p - 1) {
            exp_v[pos] = 0;
            pos--;
        }
        if (pos < 0) break;
        exp_v[pos]++;
    }
    M_CMP_DIM = m;
    if (dim > 1) qsort(mons, (size_t)dim, sizeof(Monom), cmp_monom_revdeg);

    uint8_t *coords = (uint8_t *)malloc((size_t)n * (size_t)m);
    if (!coords) fail_msg(2, "OOM coords");
    for (int idx = 0; idx < n; idx++) {
        int tmp = idx;
        for (int i = 0; i < m; i++) {
            coords[idx * m + i] = (uint8_t)(tmp % p);
            tmp /= p;
        }
    }
    int powtab[24][24];
    for (int a = 0; a < p; a++) {
        powtab[a][0] = 1;
        for (int e = 1; e < p; e++) powtab[a][e] = (powtab[a][e - 1] * a) % p;
    }
    uint8_t *H = (uint8_t *)malloc((size_t)dim * (size_t)n);
    if (!H) fail_msg(2, "OOM H");
    for (int row = 0; row < dim; row++) {
        uint8_t *dst = H + (size_t)row * (size_t)n;
        for (int c = 0; c < n; c++) {
            int v = 1;
            const uint8_t *x = coords + (size_t)c * (size_t)m;
            for (int i = 0; i < m; i++) {
                if (mons[row].e[i]) v = (v * powtab[x[i]][mons[row].e[i]]) % p;
            }
            dst[c] = (uint8_t)v;
        }
    }
    free(coords);
    free(mons);
    *out_dim = dim;
    *out_n = n;
    return H;
}

typedef struct {
    const uint8_t *H;
    int dim, n, p, tid, nthreads;
    uint64_t bad_pairs, bad_triples, pairs, triples;
} TriorthArg;

static void *worker_triorth(void *varg) {
    TriorthArg *arg = (TriorthArg *)varg;
    const uint8_t *H = arg->H;
    int D = arg->dim, n = arg->n, p = arg->p;
    uint8_t *prod = (uint8_t *)malloc((size_t)n);
    if (!prod) _exit(2);
    uint64_t bp = 0, bt = 0, cp = 0, ct = 0;
    for (int a = arg->tid; a < D && !stop_requested(); a += arg->nthreads) {
        const uint8_t *Ha = H + (size_t)a * (size_t)n;
        for (int b = a; b < D && !stop_requested(); b++) {
            const uint8_t *Hb = H + (size_t)b * (size_t)n;
            uint64_t psum = 0;
            for (int j = 0; j < n; j++) {
                int ab = (int)Ha[j] * (int)Hb[j];
                psum += (uint64_t)ab;
                prod[j] = (uint8_t)(ab % p);
            }
            cp++;
            if ((int)(psum % (uint64_t)p) != 0) bp++;
            for (int c = b; c < D; c++) {
                const uint8_t *Hc = H + (size_t)c * (size_t)n;
                uint64_t tsum = 0;
                for (int j = 0; j < n; j++) tsum += (uint64_t)prod[j] * (uint64_t)Hc[j];
                ct++;
                if ((int)(tsum % (uint64_t)p) != 0) bt++;
            }
        }
    }
    free(prod);
    arg->bad_pairs = bp;
    arg->bad_triples = bt;
    arg->pairs = cp;
    arg->triples = ct;
    return NULL;
}

static void check_triorthogonality(const uint8_t *H, int dim, int n, int p, int nthreads) {
    pthread_t th[16];
    TriorthArg args[16];
    for (int t = 0; t < nthreads; t++) args[t] = (TriorthArg){H, dim, n, p, t, nthreads, 0, 0, 0, 0};
    spawn_threads(th, nthreads, worker_triorth, args, sizeof(TriorthArg));
    uint64_t bp = 0, bt = 0, cp = 0, ct = 0;
    for (int t = 0; t < nthreads; t++) {
        bp += args[t].bad_pairs;
        bt += args[t].bad_triples;
        cp += args[t].pairs;
        ct += args[t].triples;
    }
    printf("TRIORTH pairs=%" PRIu64 " triples=%" PRIu64 " bad_pairs=%" PRIu64 " bad_triples=%" PRIu64 "\n",
           cp, ct, bp, bt);
    if (bp != 0 || bt != 0) fail_msg(2, "space failed triorthogonality check");
}

static int rref_backward(uint8_t *M, int rows, int cols, int p, int *piv_cols) {
    int rk = 0;
    for (int c = cols - 1; c >= 0 && rk < rows; c--) {
        int piv = -1;
        for (int r = rk; r < rows; r++) {
            if (M[(size_t)r * (size_t)cols + (size_t)c] != 0) {
                piv = r;
                break;
            }
        }
        if (piv < 0) continue;
        if (piv != rk) {
            for (int j = 0; j < cols; j++) {
                uint8_t tmp = M[(size_t)rk * (size_t)cols + (size_t)j];
                M[(size_t)rk * (size_t)cols + (size_t)j] = M[(size_t)piv * (size_t)cols + (size_t)j];
                M[(size_t)piv * (size_t)cols + (size_t)j] = tmp;
            }
        }
        int inv = INV_P[M[(size_t)rk * (size_t)cols + (size_t)c]];
        if (inv != 1) {
            uint8_t *rp = M + (size_t)rk * (size_t)cols;
            for (int j = 0; j < cols; j++) rp[j] = (uint8_t)((rp[j] * inv) % p);
        }
        const uint8_t *rp = M + (size_t)rk * (size_t)cols;
        for (int r = 0; r < rows; r++) {
            if (r == rk) continue;
            int f = M[(size_t)r * (size_t)cols + (size_t)c];
            if (!f) continue;
            int mf = p - f;
            uint8_t *rr = M + (size_t)r * (size_t)cols;
            for (int j = 0; j < cols; j++) rr[j] = (uint8_t)((rr[j] + mf * rp[j]) % p);
        }
        if (piv_cols) piv_cols[rk] = c;
        rk++;
    }
    return rk;
}

static void shorten_left_kernel(const uint8_t *H, int dim, int n_full, const int *s_cols, int k,
                                const int *keep_orig, int n_keep, int p,
                                uint8_t **out_g1, uint8_t **out_g0) {
    int width = k + dim;
    uint8_t *aug = (uint8_t *)calloc((size_t)dim * (size_t)width, 1);
    if (!aug) fail_msg(2, "OOM aug");
    for (int r = 0; r < dim; r++) {
        for (int j = 0; j < k; j++) {
            aug[(size_t)r * (size_t)width + (size_t)j] = H[(size_t)r * (size_t)n_full + (size_t)s_cols[j]];
        }
        aug[(size_t)r * (size_t)width + (size_t)(k + r)] = 1;
    }
    int rk = 0;
    int *row_for_s = (int *)malloc((size_t)(k ? k : 1) * sizeof(int));
    if (!row_for_s) fail_msg(2, "OOM row_for_s");
    for (int j = k - 1; j >= 0; j--) {
        int piv = -1;
        for (int r = rk; r < dim; r++) {
            if (aug[(size_t)r * (size_t)width + (size_t)j] != 0) {
                piv = r;
                break;
            }
        }
        if (piv < 0) fail_msg(2, "rank-deficient puncture set S");
        if (piv != rk) {
            for (int c = 0; c < width; c++) {
                uint8_t tmp = aug[(size_t)rk * (size_t)width + (size_t)c];
                aug[(size_t)rk * (size_t)width + (size_t)c] = aug[(size_t)piv * (size_t)width + (size_t)c];
                aug[(size_t)piv * (size_t)width + (size_t)c] = tmp;
            }
        }
        int inv = INV_P[aug[(size_t)rk * (size_t)width + (size_t)j]];
        if (inv != 1) {
            uint8_t *rp = aug + (size_t)rk * (size_t)width;
            for (int c = 0; c < width; c++) rp[c] = (uint8_t)((rp[c] * inv) % p);
        }
        const uint8_t *rp = aug + (size_t)rk * (size_t)width;
        for (int r = 0; r < dim; r++) {
            if (r == rk) continue;
            int f = aug[(size_t)r * (size_t)width + (size_t)j];
            if (!f) continue;
            int mf = p - f;
            uint8_t *rr = aug + (size_t)r * (size_t)width;
            for (int c = 0; c < width; c++) rr[c] = (uint8_t)((rr[c] + mf * rp[c]) % p);
        }
        row_for_s[j] = rk;
        rk++;
    }
    int rho = dim - k;
    uint8_t *g1 = (uint8_t *)calloc((size_t)(k ? k : 1) * (size_t)n_keep, 1);
    uint8_t *g0 = (uint8_t *)calloc((size_t)rho * (size_t)n_keep, 1);
    if (!g1 || !g0) fail_msg(2, "OOM g1/g0");

    for (int j = 0; j < k; j++) {
        const uint8_t *coef = aug + (size_t)row_for_s[j] * (size_t)width + (size_t)k;
        uint8_t *dst = g1 + (size_t)j * (size_t)n_keep;
        for (int c = 0; c < n_keep; c++) {
            int col_h = keep_orig[c];
            uint32_t acc = 0;
            for (int t = 0; t < dim; t++) {
                if (coef[t]) acc += (uint32_t)coef[t] * (uint32_t)H[(size_t)t * (size_t)n_full + (size_t)col_h];
            }
            dst[c] = (uint8_t)(acc % (uint32_t)p);
        }
    }
    for (int i = 0; i < rho; i++) {
        const uint8_t *coef = aug + (size_t)(k + i) * (size_t)width + (size_t)k;
        uint8_t *dst = g0 + (size_t)i * (size_t)n_keep;
        for (int c = 0; c < n_keep; c++) {
            int col_h = keep_orig[c];
            uint32_t acc = 0;
            for (int t = 0; t < dim; t++) {
                if (coef[t]) acc += (uint32_t)coef[t] * (uint32_t)H[(size_t)t * (size_t)n_full + (size_t)col_h];
            }
            dst[c] = (uint8_t)(acc % (uint32_t)p);
        }
    }
    free(row_for_s);
    free(aug);
    *out_g1 = g1;
    *out_g0 = g0;
}

static void verify_rowspace_invariance_bwd(const uint8_t *g0_orig, const uint8_t *g0_bwd,
                                           const int *piv_cols, int rho, int n, int p,
                                           const int *perm_k) {
    uint8_t *row = (uint8_t *)malloc((size_t)n);
    if (!row) fail_msg(2, "OOM rowspace check");
    for (int r = 0; r < rho; r++) {
        const uint8_t *src = g0_orig + (size_t)r * (size_t)n;
        for (int c = 0; c < n; c++) row[perm_k[c]] = src[c];
        for (int pr = 0; pr < rho; pr++) {
            int pc = piv_cols[pr];
            int f = row[pc];
            if (!f) continue;
            int mf = p - f;
            const uint8_t *rr = g0_bwd + (size_t)pr * (size_t)n;
            for (int c = 0; c < n; c++) row[c] = (uint8_t)((row[c] + mf * rr[c]) % p);
        }
        for (int c = 0; c < n; c++) {
            if (row[c] != 0) {
                free(row);
                fail_msg(2, "generator does NOT preserve rowspace(G0)");
            }
        }
    }
    free(row);
}

/* ------------------------------------------------------------------------- */
/* Word storage and exact raw-matrix verification                            */
/* ------------------------------------------------------------------------- */

typedef struct {
    int w;
    int col[MAX_W_LIM];
    int val[MAX_W_LIM];
    int logical_nz;
} Word;

static Word *WORDS = NULL;
static size_t WORDS_N = 0, WORDS_CAP = 0;
static pthread_mutex_t WORD_LOCK = PTHREAD_MUTEX_INITIALIZER;

static int cmp_word(const void *pa, const void *pb) {
    const Word *a = (const Word *)pa, *b = (const Word *)pb;
    if (a->w != b->w) return a->w - b->w;
    for (int i = 0; i < a->w; i++) {
        if (a->col[i] != b->col[i]) return a->col[i] - b->col[i];
    }
    for (int i = 0; i < a->w; i++) {
        if (a->val[i] != b->val[i]) return a->val[i] - b->val[i];
    }
    return 0;
}

static int record_word_working(const int *wcols, const int *wcoefs, int cnt, int max_w) {
    int ucol[MAX_W_LIM * 2], uval[MAX_W_LIM * 2], un = 0;
    for (int i = 0; i < cnt; i++) {
        int c = wcols[i];
        int v = wcoefs[i] % P;
        if (v < 0) v += P;
        if (v == 0) continue;
        int found = 0;
        for (int j = 0; j < un; j++) {
            if (ucol[j] == c) {
                uval[j] = (uval[j] + v) % P;
                found = 1;
                break;
            }
        }
        if (!found) {
            ucol[un] = c;
            uval[un] = v;
            un++;
        }
    }
    int fcol[MAX_W_LIM], fval[MAX_W_LIM], fn = 0;
    for (int i = 0; i < un; i++) {
        if (uval[i] != 0) {
            if (fn >= max_w) return 0;
            fcol[fn] = ucol[i];
            fval[fn] = uval[i];
            fn++;
        }
    }
    if (fn == 0 || fn > max_w) return 0;

    for (int r = 0; r < RHO; r++) {
        const uint8_t *gr = G0_RAW + (size_t)r * (size_t)N_COLS;
        int s = 0;
        for (int i = 0; i < fn; i++) s += (int)gr[fcol[i]] * fval[i];
        if (s % P != 0) return 0;
    }

    int log_nz = -1;
    if (IS_RM && G1_RAW) {
        log_nz = 0;
        for (int r = 0; r < K_PUNC; r++) {
            const uint8_t *gr = G1_RAW + (size_t)r * (size_t)N_COLS;
            int s = 0;
            for (int i = 0; i < fn; i++) s += (int)gr[fcol[i]] * fval[i];
            if (s % P != 0) log_nz++;
        }
    }

    Word wd;
    wd.w = fn;
    wd.logical_nz = log_nz;
    for (int i = 0; i < fn; i++) {
        wd.col[i] = COL_LABEL[fcol[i]];
        wd.val[i] = fval[i];
    }
    for (int i = 1; i < fn; i++) {
        int kc = wd.col[i], kv = wd.val[i], j = i - 1;
        while (j >= 0 && wd.col[j] > kc) {
            wd.col[j + 1] = wd.col[j];
            wd.val[j + 1] = wd.val[j];
            j--;
        }
        wd.col[j + 1] = kc;
        wd.val[j + 1] = kv;
    }
    int inv = INV_P[wd.val[0]];
    for (int i = 0; i < fn; i++) wd.val[i] = (wd.val[i] * inv) % P;

    pthread_mutex_lock(&WORD_LOCK);
    if (WORDS_N >= MAX_WORDS_STORE) {
        fprintf(stderr, "engine_sort fatal: word store exceeded MAX_WORDS_STORE (%d)\n", MAX_WORDS_STORE);
        fflush(stderr);
        _exit(2);
    }
    if (WORDS_N == WORDS_CAP) {
        WORDS_CAP = WORDS_CAP ? WORDS_CAP * 2 : 1024;
        if (WORDS_CAP > MAX_WORDS_STORE) WORDS_CAP = MAX_WORDS_STORE;
        WORDS = (Word *)realloc(WORDS, WORDS_CAP * sizeof(Word));
        if (!WORDS) {
            fprintf(stderr, "engine_sort fatal: OOM growing word store\n");
            fflush(stderr);
            _exit(2);
        }
    }
    WORDS[WORDS_N++] = wd;
    if (STOP_ON_FIRST) request_stop();
    pthread_mutex_unlock(&WORD_LOCK);
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Fast byte-vector addition & LAST-nonzero exact base-p 64-bit key          */
/* ------------------------------------------------------------------------- */

static inline const uint8_t *col_scaled_ptr(int c, int a) {
    return COL_SCALED + ((size_t)c * (size_t)P + (size_t)a) * (size_t)RHO;
}

static inline void byte_vec_add(uint8_t *dst, const uint8_t *a, const uint8_t *b) {
    int p = P;
    for (int r = 0; r < RHO; r++) {
        int s = (int)a[r] + (int)b[r];
        dst[r] = (uint8_t)(s >= p ? s - p : s);
    }
}

static inline int byte_canon_last_key(const uint8_t *v, uint64_t *out_key, int *out_inv) {
    int last_val = 0;
    for (int r = RHO - 1; r >= 0; r--) {
        if (v[r] != 0) {
            last_val = v[r];
            break;
        }
    }
    if (last_val == 0) {
        *out_key = 0;
        if (out_inv) *out_inv = 0;
        return 0;
    }
    int sc = INV_P[last_val];
    if (out_inv) *out_inv = sc;
    uint64_t key = 0;
    int start = RHO - K_PACK;
    if (sc == 1) {
        for (int i = 0; i < K_PACK; i++) {
            key += (uint64_t)v[start + i] * POW_P[i];
        }
    } else {
        const uint8_t *mrow = MUL_MOD[sc];
        for (int i = 0; i < K_PACK; i++) {
            key += (uint64_t)mrow[v[start + i]] * POW_P[i];
        }
    }
    *out_key = key;
    return 1;
}

static inline uint64_t nib_add(uint64_t a, uint64_t b) {
    uint64_t s = a + b;
    uint64_t c = ((s + NIB_ADD_BIAS) & 0x8888888888888888ULL) >> 3;
    return s - c * (uint64_t)P;
}

static inline uint64_t nib_scale(uint64_t a, int sc) {
    if (sc == 1) return a;
    if (sc == 2) return nib_add(a, a);
    uint64_t a2 = nib_add(a, a);
    if (sc == 3) return nib_add(a2, a);
    uint64_t a4 = nib_add(a2, a2);
    if (sc == 4) return a4;
    if (sc == 5) return nib_add(a4, a);
    return nib_add(a4, a2);
}

static inline int nib_canon_last_key(uint64_t r0, uint64_t r1, uint64_t *out_key) {
    int last_val = 0;
    if (r1) {
        int nib = (63 - __builtin_clzll(r1)) >> 2;
        last_val = (int)((r1 >> (nib * 4)) & 0xFU);
    } else if (r0) {
        int nib = (63 - __builtin_clzll(r0)) >> 2;
        last_val = (int)((r0 >> (nib * 4)) & 0xFU);
    } else {
        *out_key = 0;
        return 0;
    }
    int sc = INV_P[last_val];
    if (sc != 1) {
        r0 = nib_scale(r0, sc);
        r1 = nib_scale(r1, sc);
    }
    int start = RHO - K_PACK;
    uint64_t key = 0;
    int i = 0;
    while (i + 4 <= K_PACK) {
        int pos = start + i;
        uint32_t m4;
        if (pos + 4 <= 16) {
            m4 = (uint32_t)((r0 >> (pos * 4)) & 0xFFFFU);
        } else if (pos >= 16) {
            m4 = (uint32_t)((r1 >> ((pos - 16) * 4)) & 0xFFFFU);
        } else {
            int lo_n = 16 - pos;
            uint32_t lo = (uint32_t)(r0 >> (pos * 4));
            uint32_t hi = (uint32_t)(r1 & ((1ULL << ((4 - lo_n) * 4)) - 1ULL));
            m4 = lo | (hi << (lo_n * 4));
        }
        key += NIB_PACK4[m4] * POW_P[i];
        i += 4;
    }
    while (i < K_PACK) {
        int pos = start + i;
        uint64_t d = (pos < 16) ? ((r0 >> (pos * 4)) & 0xFU) : ((r1 >> ((pos - 16) * 4)) & 0xFU);
        key += d * POW_P[i];
        i++;
    }
    *out_key = key;
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Full (no-symmetry) exact sorted-array MITM (zero hash tables)             */
/* ------------------------------------------------------------------------- */

typedef struct {
    uint8_t sz;
    uint16_t c[4];
    uint8_t a[4];
    uint8_t inv_last;
} Combo;

typedef struct {
    uint64_t key;
    uint32_t id;
} SortEntry;

static Combo *COMBOS = NULL;
static size_t COMBOS_N = 0, COMBOS_CAP = 0;
static Combo *ZERO_COMBOS = NULL;
static size_t ZERO_N = 0, ZERO_CAP = 0;
static SortEntry *S_ARR = NULL;
static size_t S_ARR_N = 0, S_ARR_CAP = 0;

static int cmp_sort_entry(const void *pa, const void *pb) {
    uint64_t a = ((const SortEntry *)pa)->key;
    uint64_t b = ((const SortEntry *)pb)->key;
    return (a < b) ? -1 : (a > b);
}

static void add_zero_s(const Combo *cb) {
    if (ZERO_N == ZERO_CAP) {
        ZERO_CAP = ZERO_CAP ? ZERO_CAP * 2 : 64;
        ZERO_COMBOS = (Combo *)realloc(ZERO_COMBOS, ZERO_CAP * sizeof(Combo));
        if (!ZERO_COMBOS) fail_msg(2, "OOM zero combos");
    }
    ZERO_COMBOS[ZERO_N++] = *cb;
}

static void store_combo_s(const Combo *cb, uint64_t key) {
    if (COMBOS_N == COMBOS_CAP) {
        COMBOS_CAP = COMBOS_CAP ? COMBOS_CAP * 2 : 16384;
        COMBOS = (Combo *)realloc(COMBOS, COMBOS_CAP * sizeof(Combo));
        if (!COMBOS) fail_msg(2, "OOM combos");
    }
    uint32_t id = (uint32_t)COMBOS_N;
    COMBOS[COMBOS_N++] = *cb;
    if (S_ARR_N == S_ARR_CAP) {
        S_ARR_CAP = S_ARR_CAP ? S_ARR_CAP * 2 : 16384;
        S_ARR = (SortEntry *)realloc(S_ARR, S_ARR_CAP * sizeof(SortEntry));
        if (!S_ARR) fail_msg(2, "OOM S_ARR");
    }
    S_ARR[S_ARR_N++] = (SortEntry){key, id};
}

static void gen_store_rec(int target_sz, int depth, int start_c, Combo *cb, const uint8_t *cur, int max_w) {
    if (stop_requested()) return;
    if (depth == target_sz) {
        uint64_t key;
        int inv_l;
        if (!byte_canon_last_key(cur, &key, &inv_l)) {
            int wc[4], wv[4];
            for (int i = 0; i < cb->sz; i++) { wc[i] = cb->c[i]; wv[i] = cb->a[i]; }
            record_word_working(wc, wv, cb->sz, max_w);
            add_zero_s(cb);
            return;
        }
        Combo tmp = *cb;
        tmp.inv_last = (uint8_t)inv_l;
        store_combo_s(&tmp, key);
        return;
    }
    uint8_t nxt[MAX_RHO];
    int c_end = N_COLS - (target_sz - depth) + 1;
    for (int c = start_c; c < c_end; c++) {
        cb->c[depth] = (uint16_t)c;
        if (depth == 0) {
            cb->a[0] = 1;
            gen_store_rec(target_sz, 1, c + 1, cb, col_scaled_ptr(c, 1), max_w);
        } else {
            for (int a = 1; a < P; a++) {
                cb->a[depth] = (uint8_t)a;
                byte_vec_add(nxt, cur, col_scaled_ptr(c, a));
                gen_store_rec(target_sz, depth + 1, c + 1, cb, nxt, max_w);
            }
        }
    }
}

static void probe_sorted_arr(const Combo *cb, uint64_t key, int inv_l, int max_w) {
    size_t lo = 0, hi = S_ARR_N;
    while (lo < hi) {
        size_t mid = lo + ((hi - lo) >> 1);
        if (S_ARR[mid].key < key) lo = mid + 1;
        else hi = mid;
    }
    while (lo < S_ARR_N && S_ARR[lo].key == key) {
        const Combo *ob = &COMBOS[S_ARR[lo].id];
        if ((int)ob->sz + (int)cb->sz <= max_w) {
            int wc[8], wv[8], cnt = 0;
            for (int i = 0; i < cb->sz; i++) {
                wc[cnt] = cb->c[i];
                wv[cnt] = (cb->a[i] * inv_l) % P;
                cnt++;
            }
            for (int i = 0; i < ob->sz; i++) {
                wc[cnt] = ob->c[i];
                wv[cnt] = (P - ((ob->a[i] * ob->inv_last) % P)) % P;
                cnt++;
            }
            record_word_working(wc, wv, cnt, max_w);
        }
        lo++;
    }
}

static void gen_probe_rec(int target_sz, int depth, int start_c, Combo *cb, const uint8_t *cur, int max_w) {
    if (stop_requested()) return;
    if (depth == target_sz) {
        uint64_t key;
        int inv_l;
        if (!byte_canon_last_key(cur, &key, &inv_l)) {
            int wc[4], wv[4];
            for (int i = 0; i < cb->sz; i++) { wc[i] = cb->c[i]; wv[i] = cb->a[i]; }
            record_word_working(wc, wv, cb->sz, max_w);
            add_zero_s(cb);
            return;
        }
        probe_sorted_arr(cb, key, inv_l, max_w);
        return;
    }
    uint8_t nxt[MAX_RHO];
    int c_end = N_COLS - (target_sz - depth) + 1;
    for (int c = start_c; c < c_end; c++) {
        cb->c[depth] = (uint16_t)c;
        if (depth == 0) {
            cb->a[0] = 1;
            gen_probe_rec(target_sz, 1, c + 1, cb, col_scaled_ptr(c, 1), max_w);
        } else {
            for (int a = 1; a < P; a++) {
                cb->a[depth] = (uint8_t)a;
                byte_vec_add(nxt, cur, col_scaled_ptr(c, a));
                gen_probe_rec(target_sz, depth + 1, c + 1, cb, nxt, max_w);
            }
        }
    }
}

static void run_full_sort(int max_w) {
    int a_store = max_w / 2;
    int a_max = (max_w + 1) / 2;
    uint8_t z[MAX_RHO] = {0};
    for (int sz = 1; sz <= a_store; sz++) {
        Combo cb;
        memset(&cb, 0, sizeof(cb));
        cb.sz = (uint8_t)sz;
        gen_store_rec(sz, 0, 0, &cb, z, max_w);
    }
    if (S_ARR_N > 1) qsort(S_ARR, S_ARR_N, sizeof(SortEntry), cmp_sort_entry);
    for (size_t i = 0; i < S_ARR_N; ) {
        size_t j = i + 1;
        while (j < S_ARR_N && S_ARR[j].key == S_ARR[i].key) j++;
        for (size_t a = i; a < j; a++) {
            const Combo *ca = &COMBOS[S_ARR[a].id];
            for (size_t b = a + 1; b < j; b++) {
                const Combo *cb = &COMBOS[S_ARR[b].id];
                if ((int)ca->sz + (int)cb->sz <= max_w) {
                    int wc[8], wv[8], cnt = 0;
                    for (int t = 0; t < ca->sz; t++) {
                        wc[cnt] = ca->c[t]; wv[cnt] = (ca->a[t] * ca->inv_last) % P; cnt++;
                    }
                    for (int t = 0; t < cb->sz; t++) {
                        wc[cnt] = cb->c[t]; wv[cnt] = (P - ((cb->a[t] * cb->inv_last) % P)) % P; cnt++;
                    }
                    record_word_working(wc, wv, cnt, max_w);
                }
            }
        }
        i = j;
    }
    if (a_max > a_store) {
        Combo cb;
        memset(&cb, 0, sizeof(cb));
        cb.sz = (uint8_t)a_max;
        gen_probe_rec(a_max, 0, 0, &cb, z, max_w);
    }
    for (size_t x = 0; x < ZERO_N; x++) {
        for (size_t y = x + 1; y < ZERO_N; y++) {
            if ((int)ZERO_COMBOS[x].sz + (int)ZERO_COMBOS[y].sz <= max_w) {
                for (int lam = 1; lam < P; lam++) {
                    int wc[8], wv[8], cnt = 0;
                    for (int t = 0; t < ZERO_COMBOS[x].sz; t++) {
                        wc[cnt] = ZERO_COMBOS[x].c[t]; wv[cnt] = ZERO_COMBOS[x].a[t]; cnt++;
                    }
                    for (int t = 0; t < ZERO_COMBOS[y].sz; t++) {
                        wc[cnt] = ZERO_COMBOS[y].c[t]; wv[cnt] = (ZERO_COMBOS[y].a[t] * lam) % P; cnt++;
                    }
                    record_word_working(wc, wv, cnt, max_w);
                }
            }
        }
    }
    free(S_ARR); S_ARR = NULL; S_ARR_N = S_ARR_CAP = 0;
    free(COMBOS); COMBOS = NULL; COMBOS_N = COMBOS_CAP = 0;
    free(ZERO_COMBOS); ZERO_COMBOS = NULL; ZERO_N = ZERO_CAP = 0;
}

/* ------------------------------------------------------------------------- */
/* Fast uint64 radix/bucket sort + binary search (zero hash tables)          */
/* ------------------------------------------------------------------------- */

static inline void sort_u64_small(uint64_t *a, size_t n) {
    for (size_t i = 1; i < n; i++) {
        uint64_t v = a[i];
        size_t j = i;
        while (j > 0 && a[j - 1] > v) {
            a[j] = a[j - 1];
            j--;
        }
        a[j] = v;
    }
}

static void qsort_u64_rec(uint64_t *a, size_t n) {
    while (n > 24) {
        uint64_t p0 = a[0], pm = a[n >> 1], p1 = a[n - 1];
        uint64_t piv = (p0 < pm) ? ((pm < p1) ? pm : ((p0 < p1) ? p1 : p0))
                                 : ((p0 < p1) ? p0 : ((pm < p1) ? p1 : pm));
        size_t i = 0, j = n - 1;
        for (;;) {
            while (a[i] < piv) i++;
            while (a[j] > piv) j--;
            if (i >= j) break;
            uint64_t t = a[i]; a[i] = a[j]; a[j] = t;
            i++; j--;
        }
        if (j + 1 < n - (j + 1)) {
            qsort_u64_rec(a, j + 1);
            a += j + 1;
            n -= j + 1;
        } else {
            qsort_u64_rec(a + j + 1, n - (j + 1));
            n = j + 1;
        }
    }
    sort_u64_small(a, n);
}

static inline int bsearch_u64_range(const uint64_t *arr, uint32_t lo, uint32_t hi, uint64_t key) {
    while (lo < hi) {
        uint32_t mid = lo + ((hi - lo) >> 1);
        uint64_t v = arr[mid];
        if (v < key) lo = mid + 1U;
        else if (v > key) hi = mid;
        else return 1;
    }
    return 0;
}

static inline int bsearch_u64_range_u64(const uint64_t *arr, uint64_t lo, uint64_t hi, uint64_t key) {
    while (lo < hi) {
        uint64_t mid = lo + ((hi - lo) >> 1);
        uint64_t v = arr[mid];
        if (v < key) lo = mid + 1ULL;
        else if (v > key) hi = mid;
        else return 1;
    }
    return 0;
}

typedef struct {
    int tid, nthreads, max_w;
} ThrArg;

/* ------------------------------------------------------------------------- */
/* Orbit-reduced w <= 5 (sorted B_2 + directory binary search)               */
/* ------------------------------------------------------------------------- */

#define SINGLETON_C2 0xFFFFU

typedef struct {
    uint64_t key;
    uint16_t c1;
    uint16_t c2; /* SINGLETON_C2 => singleton */
    uint8_t a2;
} PairRec;

static PairRec *P_ARR = NULL;
static size_t P_ARR_N = 0;
static uint32_t *P_DIR = NULL;
static unsigned P_SHIFT = 44U;
static uint32_t P_NBUCKETS = 0;

static int cmp_pair_rec(const void *pa, const void *pb) {
    uint64_t a = ((const PairRec *)pa)->key;
    uint64_t b = ((const PairRec *)pb)->key;
    return (a < b) ? -1 : (a > b);
}

static void build_sorted_b2(int include_singletons, int max_w) {
    size_t max_entries = (size_t)N_COLS + (size_t)N_COLS * (size_t)(N_COLS - 1) / 2U * (size_t)(P - 1);
    P_ARR = (PairRec *)malloc((max_entries ? max_entries : 1U) * sizeof(PairRec));
    if (!P_ARR) fail_msg(2, "OOM P_ARR");
    P_ARR_N = 0;
    uint8_t vs[MAX_RHO];
    uint64_t key;
    for (int c1 = 0; c1 < N_COLS; c1++) {
        const uint8_t *v1 = col_scaled_ptr(c1, 1);
        if (include_singletons) {
            if (byte_canon_last_key(v1, &key, NULL)) {
                P_ARR[P_ARR_N++] = (PairRec){key, (uint16_t)c1, SINGLETON_C2, 0U};
            } else {
                int wc[1] = {c1}, wv[1] = {1};
                record_word_working(wc, wv, 1, max_w);
            }
        }
        if (max_w >= 4 || !include_singletons) {
            for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                for (int a2 = 1; a2 < P; a2++) {
                    byte_vec_add(vs, v1, col_scaled_ptr(c2, a2));
                    if (byte_canon_last_key(vs, &key, NULL)) {
                        P_ARR[P_ARR_N++] = (PairRec){key, (uint16_t)c1, (uint16_t)c2, (uint8_t)a2};
                    } else if (include_singletons) {
                        int wc[2] = {c1, c2}, wv[2] = {1, a2};
                        record_word_working(wc, wv, 2, max_w);
                    }
                }
            }
        }
    }
    if (P_ARR_N > 1) qsort(P_ARR, P_ARR_N, sizeof(PairRec), cmp_pair_rec);
    uint64_t max_k = POW_P[K_PACK];
    unsigned bits = 0;
    uint64_t tmp = max_k;
    while (tmp > 0) { tmp >>= 1; bits++; }
    P_SHIFT = (bits > 20U) ? (bits - 20U) : 0U;
    P_NBUCKETS = (uint32_t)((max_k >> P_SHIFT) + 2U);
    P_DIR = (uint32_t *)calloc((size_t)P_NBUCKETS + 1U, sizeof(uint32_t));
    if (!P_DIR) fail_msg(2, "OOM P_DIR");
    for (size_t i = 0; i < P_ARR_N; i++) P_DIR[(P_ARR[i].key >> P_SHIFT) + 1U]++;
    for (uint32_t b = 1; b <= P_NBUCKETS; b++) P_DIR[b] += P_DIR[b - 1];
}

static void probe_sorted_w5(const uint8_t *v, const int *lcols, const int *lcoefs, int lcnt, int max_w) {
    uint64_t key;
    if (!byte_canon_last_key(v, &key, NULL)) {
        record_word_working(lcols, lcoefs, lcnt, max_w);
        return;
    }
    uint32_t b = (uint32_t)(key >> P_SHIFT);
    if (b >= P_NBUCKETS) return;
    uint32_t lo = P_DIR[b], hi = P_DIR[b + 1U];
    while (lo < hi) {
        uint32_t mid = lo + ((hi - lo) >> 1);
        if (P_ARR[mid].key < key) lo = mid + 1U;
        else hi = mid;
    }
    while (lo < P_ARR_N && P_ARR[lo].key == key) {
        int c1 = (int)P_ARR[lo].c1;
        int c2 = (int)P_ARR[lo].c2;
        int a2 = (int)P_ARR[lo].a2;
        int wc[8], wv[8];
        for (int i = 0; i < lcnt; i++) { wc[i] = lcols[i]; wv[i] = lcoefs[i]; }
        int cnt = lcnt;
        wc[cnt] = c1;
        if (c2 != (int)SINGLETON_C2) wc[cnt + 1] = c2;
        for (int lam = 1; lam < P; lam++) {
            wv[cnt] = lam;
            if (c2 != (int)SINGLETON_C2) wv[cnt + 1] = (a2 * lam) % P;
            if (record_word_working(wc, wv, (c2 == (int)SINGLETON_C2) ? cnt + 1 : cnt + 2, max_w)) break;
        }
        lo++;
    }
}

static void *worker_sort_w5(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    int max_w = a->max_w;
    int lhs_max = (max_w >= 5) ? 3 : ((max_w >= 3) ? 2 : 1);
    uint8_t s1[MAX_RHO], s2[MAX_RHO];
    int work_idx = 0;
    for (int oi = 0; oi < NUM_ORBITS && !stop_requested(); oi++) {
        int x0 = ORB_START[oi];
        const uint8_t *v0 = col_scaled_ptr(x0, 1);
        if (oi % a->nthreads == a->tid) {
            int lc1[1] = {x0}, lv1[1] = {1};
            probe_sorted_w5(v0, lc1, lv1, 1, max_w);
        }
        if (lhs_max < 2) continue;
        for (int c1 = x0 + 1; c1 < N_COLS && !stop_requested(); c1++) {
            if ((work_idx++) % a->nthreads != a->tid) continue;
            for (int a1 = 1; a1 < P; a1++) {
                byte_vec_add(s1, v0, col_scaled_ptr(c1, a1));
                int lc2[2] = {x0, c1}, lv2[2] = {1, a1};
                probe_sorted_w5(s1, lc2, lv2, 2, max_w);
                if (lhs_max >= 3) {
                    for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            byte_vec_add(s2, s1, col_scaled_ptr(c2, a2));
                            int lc3[3] = {x0, c1, c2}, lv3[3] = {1, a1, a2};
                            probe_sorted_w5(s2, lc3, lv3, 3, max_w);
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_orb_sort_w5(int max_w, int nthreads) {
    build_sorted_b2(1, max_w);
    pthread_t th[16];
    ThrArg args[16];
    for (int t = 0; t < nthreads; t++) args[t] = (ThrArg){t, nthreads, max_w};
    spawn_threads(th, nthreads, worker_sort_w5, args, sizeof(ThrArg));
    free(P_ARR); P_ARR = NULL;
    free(P_DIR); P_DIR = NULL;
}

/* ------------------------------------------------------------------------- */
/* Orbit-reduced w = 6 (3 + 3 zero-self-match radix-sorted exact base-p)     */
/* ------------------------------------------------------------------------- */

static void run_case2_leaders4_sort(int max_w) {
    if (NUM_ORBITS < 4) return;
    build_sorted_b2(0, max_w);
    uint8_t s1[MAX_RHO], s2[MAX_RHO], s3[MAX_RHO];
    for (int o0 = 0; o0 < NUM_ORBITS && !stop_requested(); o0++) {
        int x0 = ORB_START[o0];
        const uint8_t *v0 = col_scaled_ptr(x0, 1);
        for (int o1 = o0 + 1; o1 < NUM_ORBITS && !stop_requested(); o1++) {
            int x1 = ORB_START[o1];
            for (int a1 = 1; a1 < P; a1++) {
                byte_vec_add(s1, v0, col_scaled_ptr(x1, a1));
                for (int o2 = o1 + 1; o2 < NUM_ORBITS && !stop_requested(); o2++) {
                    int x2 = ORB_START[o2];
                    for (int a2 = 1; a2 < P; a2++) {
                        byte_vec_add(s2, s1, col_scaled_ptr(x2, a2));
                        for (int o3 = o2 + 1; o3 < NUM_ORBITS; o3++) {
                            int x3 = ORB_START[o3];
                            for (int a3 = 1; a3 < P; a3++) {
                                byte_vec_add(s3, s2, col_scaled_ptr(x3, a3));
                                int lc[4] = {x0, x1, x2, x3}, lv[4] = {1, a1, a2, a3};
                                probe_sorted_w5(s3, lc, lv, 4, max_w);
                            }
                        }
                    }
                }
            }
        }
    }
    free(P_ARR); P_ARR = NULL;
    free(P_DIR); P_DIR = NULL;
}

static uint64_t *S_KEYS = NULL;
static uint32_t *S_DIR = NULL;
static uint32_t *S_CUR = NULL;
static unsigned S_SHIFT = 40U;
static uint32_t S_NBUCKETS = 0;
static int S_ORB_LO = 0, S_ORB_HI = 0;
static int S_USE_NIB = 0;
static int S_NEXT_I = 0;
static int S_SKIP_LEADER_I = 1;

typedef struct {
    uint64_t key;
    int i, j, k;
    uint8_t aj, ak;
} S6Hit;

static S6Hit *S6_HITS = NULL;
static size_t S6_HITS_N = 0, S6_HITS_CAP = 0;
static _Atomic int S_OVERFLOW = 0;
static pthread_mutex_t S_LOCK = PTHREAD_MUTEX_INITIALIZER;

static int cmp_s6hit(const void *pa, const void *pb) {
    uint64_t a = ((const S6Hit *)pa)->key;
    uint64_t b = ((const S6Hit *)pb)->key;
    return (a < b) ? -1 : (a > b);
}

static void *worker_s6_count(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    uint32_t *loc = (uint32_t *)calloc(S_NBUCKETS, sizeof(uint32_t));
    if (!loc) _exit(2);
    int work = 0;
    if (S_USE_NIB) {
        for (int oi = S_ORB_LO; oi < S_ORB_HI && !stop_requested(); oi++) {
            int x0 = ORB_START[oi];
            uint64_t x00 = NIB_C0[x0][1], x01 = NIB_C1[x0][1];
            for (int c1 = x0 + 1; c1 < N_COLS && !stop_requested(); c1++) {
                if ((work++) % a->nthreads != a->tid) continue;
                for (int a1 = 1; a1 < P; a1++) {
                    uint64_t t0 = nib_add(x00, NIB_C0[c1][a1]);
                    uint64_t t1 = nib_add(x01, NIB_C1[c1][a1]);
                    for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            uint64_t key;
                            if (nib_canon_last_key(nib_add(t0, NIB_C0[c2][a2]),
                                                   nib_add(t1, NIB_C1[c2][a2]), &key)) {
                                loc[key >> S_SHIFT]++;
                            }
                        }
                    }
                }
            }
        }
    } else {
        uint8_t s1[MAX_RHO], s2[MAX_RHO];
        for (int oi = S_ORB_LO; oi < S_ORB_HI && !stop_requested(); oi++) {
            int x0 = ORB_START[oi];
            const uint8_t *v0 = col_scaled_ptr(x0, 1);
            for (int c1 = x0 + 1; c1 < N_COLS && !stop_requested(); c1++) {
                if ((work++) % a->nthreads != a->tid) continue;
                for (int a1 = 1; a1 < P; a1++) {
                    byte_vec_add(s1, v0, col_scaled_ptr(c1, a1));
                    for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            byte_vec_add(s2, s1, col_scaled_ptr(c2, a2));
                            uint64_t key;
                            if (byte_canon_last_key(s2, &key, NULL)) loc[key >> S_SHIFT]++;
                        }
                    }
                }
            }
        }
    }
    pthread_mutex_lock(&S_LOCK);
    for (uint32_t b = 0; b < S_NBUCKETS; b++) {
        if (S_DIR[b + 1U] > UINT32_MAX - loc[b]) {
            fprintf(stderr, "engine_sort fatal: weight-6 bucket count overflow\n");
            fflush(stderr);
            _exit(2);
        }
        S_DIR[b + 1U] += loc[b];
    }
    pthread_mutex_unlock(&S_LOCK);
    free(loc);
    return NULL;
}

static void *worker_s6_scatter(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    int work = 0;
    if (S_USE_NIB) {
        for (int oi = S_ORB_LO; oi < S_ORB_HI && !stop_requested(); oi++) {
            int x0 = ORB_START[oi];
            uint64_t x00 = NIB_C0[x0][1], x01 = NIB_C1[x0][1];
            for (int c1 = x0 + 1; c1 < N_COLS && !stop_requested(); c1++) {
                if ((work++) % a->nthreads != a->tid) continue;
                for (int a1 = 1; a1 < P; a1++) {
                    uint64_t t0 = nib_add(x00, NIB_C0[c1][a1]);
                    uint64_t t1 = nib_add(x01, NIB_C1[c1][a1]);
                    for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            uint64_t key;
                            if (nib_canon_last_key(nib_add(t0, NIB_C0[c2][a2]),
                                                   nib_add(t1, NIB_C1[c2][a2]), &key)) {
                                uint32_t b = (uint32_t)(key >> S_SHIFT);
                                uint32_t pos = __atomic_fetch_add(&S_CUR[b], 1U, __ATOMIC_RELAXED);
                                S_KEYS[pos] = key;
                            }
                        }
                    }
                }
            }
        }
    } else {
        uint8_t s1[MAX_RHO], s2[MAX_RHO];
        for (int oi = S_ORB_LO; oi < S_ORB_HI && !stop_requested(); oi++) {
            int x0 = ORB_START[oi];
            const uint8_t *v0 = col_scaled_ptr(x0, 1);
            for (int c1 = x0 + 1; c1 < N_COLS && !stop_requested(); c1++) {
                if ((work++) % a->nthreads != a->tid) continue;
                for (int a1 = 1; a1 < P; a1++) {
                    byte_vec_add(s1, v0, col_scaled_ptr(c1, a1));
                    for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            byte_vec_add(s2, s1, col_scaled_ptr(c2, a2));
                            uint64_t key;
                            if (byte_canon_last_key(s2, &key, NULL)) {
                                uint32_t b = (uint32_t)(key >> S_SHIFT);
                                uint32_t pos = __atomic_fetch_add(&S_CUR[b], 1U, __ATOMIC_RELAXED);
                                S_KEYS[pos] = key;
                            }
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

static void *worker_sort_buckets(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    for (uint32_t b = (uint32_t)a->tid; b < S_NBUCKETS && !stop_requested(); b += (uint32_t)a->nthreads) {
        uint32_t lo = S_DIR[b], hi = S_DIR[b + 1U];
        if (hi - lo > 1U) qsort_u64_rec(S_KEYS + lo, (size_t)(hi - lo));
    }
    return NULL;
}

typedef struct {
    uint64_t key;
    uint32_t b, lo, hi;
    int i, j, k;
    uint8_t aj, ak;
} S6Pipe;

#define S_PIPE_N 32
#define S_PIPE_MASK (S_PIPE_N - 1)

static inline void s6_stage2_finish(const S6Pipe *it) {
    if (it->lo < it->hi && bsearch_u64_range(S_KEYS, it->lo, it->hi, it->key)) {
        pthread_mutex_lock(&S_LOCK);
        if (S6_HITS_N < S6_HITS_CAP) {
            S6_HITS[S6_HITS_N++] = (S6Hit){it->key, it->i, it->j, it->k, it->aj, it->ak};
        } else {
            atomic_store_explicit(&S_OVERFLOW, 1, memory_order_relaxed);
        }
        pthread_mutex_unlock(&S_LOCK);
    }
}

static inline void s6_submit(S6Pipe *p1, uint32_t *h1, uint32_t *c1,
                             S6Pipe *p2, uint32_t *h2, uint32_t *c2,
                             uint64_t key, int i, int j, int k, uint8_t aj, uint8_t ak) {
    uint32_t b = (uint32_t)(key >> S_SHIFT);
    __builtin_prefetch(&S_DIR[b], 0, 1);
    if (*c1 == S_PIPE_N) {
        S6Pipe item = p1[*h1];
        item.lo = S_DIR[item.b];
        item.hi = S_DIR[item.b + 1U];
        if (item.lo < item.hi) {
            uint32_t mid = item.lo + ((item.hi - item.lo) >> 1);
            __builtin_prefetch(&S_KEYS[mid], 0, 1);
        }
        if (*c2 == S_PIPE_N) {
            s6_stage2_finish(&p2[*h2]);
        } else {
            (*c2)++;
        }
        p2[*h2] = item;
        *h2 = (*h2 + 1U) & S_PIPE_MASK;
    } else {
        (*c1)++;
    }
    p1[*h1] = (S6Pipe){key, b, 0, 0, i, j, k, aj, ak};
    *h1 = (*h1 + 1U) & S_PIPE_MASK;
}

static void *worker_s6_probe(void *varg) {
    (void)varg;
    S6Pipe p1[S_PIPE_N], p2[S_PIPE_N];
    uint32_t h1 = 0, c1 = 0, h2 = 0, c2 = 0;
    uint8_t s1[MAX_RHO], s2[MAX_RHO];

    for (;;) {
        if (stop_requested()) break;
        int i = __atomic_fetch_add(&S_NEXT_I, 1, __ATOMIC_RELAXED);
        if (i >= N_COLS - 2) break;
        if (S_SKIP_LEADER_I && IS_LEADER[i]) continue;
        if (S_USE_NIB) {
            uint64_t i0 = NIB_C0[i][1], i1 = NIB_C1[i][1];
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    uint64_t t0 = nib_add(i0, NIB_C0[j][aj]);
                    uint64_t t1 = nib_add(i1, NIB_C1[j][aj]);
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            uint64_t key;
                            if (!nib_canon_last_key(nib_add(t0, NIB_C0[k][ak]),
                                                    nib_add(t1, NIB_C1[k][ak]), &key)) continue;
                            s6_submit(p1, &h1, &c1, p2, &h2, &c2, key, i, j, k, (uint8_t)aj, (uint8_t)ak);
                        }
                    }
                }
            }
        } else {
            const uint8_t *vi = col_scaled_ptr(i, 1);
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    byte_vec_add(s1, vi, col_scaled_ptr(j, aj));
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            byte_vec_add(s2, s1, col_scaled_ptr(k, ak));
                            uint64_t key;
                            if (!byte_canon_last_key(s2, &key, NULL)) continue;
                            s6_submit(p1, &h1, &c1, p2, &h2, &c2, key, i, j, k, (uint8_t)aj, (uint8_t)ak);
                        }
                    }
                }
            }
        }
    }
    uint32_t pos1 = (h1 + S_PIPE_N - c1) & S_PIPE_MASK;
    while (c1--) {
        S6Pipe item = p1[pos1];
        item.lo = S_DIR[item.b];
        item.hi = S_DIR[item.b + 1U];
        if (c2 == S_PIPE_N) {
            s6_stage2_finish(&p2[h2]);
        } else {
            c2++;
        }
        p2[h2] = item;
        h2 = (h2 + 1U) & S_PIPE_MASK;
        pos1 = (pos1 + 1U) & S_PIPE_MASK;
    }
    uint32_t pos2 = (h2 + S_PIPE_N - c2) & S_PIPE_MASK;
    while (c2--) {
        s6_stage2_finish(&p2[pos2]);
        pos2 = (pos2 + 1U) & S_PIPE_MASK;
    }
    return NULL;
}

static void s6_verify_key(uint64_t key, int x0, int c1, int c2, int a1, int a2) {
    size_t lo = 0, hi = S6_HITS_N;
    while (lo < hi) {
        size_t mid = lo + ((hi - lo) >> 1);
        if (S6_HITS[mid].key < key) lo = mid + 1U;
        else hi = mid;
    }
    while (lo < S6_HITS_N && S6_HITS[lo].key == key) {
        const S6Hit *h = &S6_HITS[lo];
        int wc[6] = {x0, c1, c2, h->i, h->j, h->k};
        int wv[6];
        wv[0] = 1; wv[1] = a1; wv[2] = a2;
        for (int lam = 1; lam < P; lam++) {
            wv[3] = lam;
            wv[4] = (h->aj * lam) % P;
            wv[5] = (h->ak * lam) % P;
            if (record_word_working(wc, wv, 6, 6)) break;
        }
        lo++;
    }
}

static void *worker_s6_verify(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    int work = 0;
    if (S_USE_NIB) {
        for (int oi = S_ORB_LO; oi < S_ORB_HI && !stop_requested(); oi++) {
            int x0 = ORB_START[oi];
            uint64_t x00 = NIB_C0[x0][1], x01 = NIB_C1[x0][1];
            for (int c1 = x0 + 1; c1 < N_COLS && !stop_requested(); c1++) {
                if ((work++) % a->nthreads != a->tid) continue;
                for (int a1 = 1; a1 < P; a1++) {
                    uint64_t t0 = nib_add(x00, NIB_C0[c1][a1]);
                    uint64_t t1 = nib_add(x01, NIB_C1[c1][a1]);
                    for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            uint64_t key;
                            if (nib_canon_last_key(nib_add(t0, NIB_C0[c2][a2]),
                                                   nib_add(t1, NIB_C1[c2][a2]), &key)) {
                                s6_verify_key(key, x0, c1, c2, a1, a2);
                            }
                        }
                    }
                }
            }
        }
    } else {
        uint8_t s1[MAX_RHO], s2[MAX_RHO];
        for (int oi = S_ORB_LO; oi < S_ORB_HI && !stop_requested(); oi++) {
            int x0 = ORB_START[oi];
            const uint8_t *v0 = col_scaled_ptr(x0, 1);
            for (int c1 = x0 + 1; c1 < N_COLS && !stop_requested(); c1++) {
                if ((work++) % a->nthreads != a->tid) continue;
                for (int a1 = 1; a1 < P; a1++) {
                    byte_vec_add(s1, v0, col_scaled_ptr(c1, a1));
                    for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            byte_vec_add(s2, s1, col_scaled_ptr(c2, a2));
                            uint64_t key;
                            if (byte_canon_last_key(s2, &key, NULL)) {
                                s6_verify_key(key, x0, c1, c2, a1, a2);
                            }
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_orb_sort_w6(int nthreads) {
    run_orb_sort_w5(5, nthreads);
    if (stop_requested()) return;
    run_case2_leaders4_sort(6);
    if (stop_requested()) return;

    S_USE_NIB = ((P == 5 || P == 7) && RHO <= 32) ? 1 : 0;
    S_SKIP_LEADER_I = 1;

    uint64_t max_k = POW_P[K_PACK];
    unsigned bits = 0;
    uint64_t tmp = max_k;
    while (tmp > 0) { tmp >>= 1; bits++; }
    S_SHIFT = (bits > 22U) ? (bits - 22U) : 0U;
    S_NBUCKETS = (uint32_t)((max_k >> S_SHIFT) + 2U);

    S_DIR = (uint32_t *)malloc(((size_t)S_NBUCKETS + 1U) * sizeof(uint32_t));
    S_CUR = (uint32_t *)malloc(((size_t)S_NBUCKETS + 1U) * sizeof(uint32_t));
    S6_HITS_CAP = 20000000U;
    S6_HITS = (S6Hit *)malloc(S6_HITS_CAP * sizeof(S6Hit));
    if (!S_DIR || !S_CUR || !S6_HITS) fail_msg(2, "OOM S_DIR/S6_HITS");

    uint64_t batch_cap = 260000000ULL; /* <= 2.08 GB for uint64_t keys per pass */
    int oi = 0;
    while (oi < NUM_ORBITS && !stop_requested()) {
        int lo = oi;
        uint64_t acc = 0;
        while (oi < NUM_ORBITS) {
            uint64_t rem = (uint64_t)(N_COLS - ORB_START[oi] - 1);
            uint64_t add = (rem * (rem > 0 ? rem - 1 : 0) / 2ULL) * (uint64_t)((P - 1) * (P - 1));
            if (add > (uint64_t)UINT32_MAX) fail_msg(2, "weight-6 single-orbit count exceeds uint32_t");
            if (oi > lo && acc + add > batch_cap) break;
            acc += add;
            oi++;
        }
        S_ORB_LO = lo;
        S_ORB_HI = oi;
        memset(S_DIR, 0, ((size_t)S_NBUCKETS + 1U) * sizeof(uint32_t));
        pthread_t th[16];
        ThrArg args[16];
        for (int t = 0; t < nthreads; t++) args[t] = (ThrArg){t, nthreads, 6};

        spawn_threads(th, nthreads, worker_s6_count, args, sizeof(ThrArg));
        for (uint32_t b = 1; b <= S_NBUCKETS; b++) {
            if (S_DIR[b] > UINT32_MAX - S_DIR[b - 1]) fail_msg(2, "weight-6 prefix sum overflow");
            S_DIR[b] += S_DIR[b - 1];
        }
        uint32_t total = S_DIR[S_NBUCKETS];
        if (total == 0) continue;

        size_t kbytes = (size_t)total * sizeof(uint64_t);
        S_KEYS = (uint64_t *)mmap(NULL, kbytes, PROT_READ | PROT_WRITE,
                                  MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (S_KEYS == MAP_FAILED) fail_msg(2, "mmap S_KEYS failed");
#ifdef MADV_HUGEPAGE
        madvise(S_KEYS, kbytes, MADV_HUGEPAGE);
#endif
        memcpy(S_CUR, S_DIR, ((size_t)S_NBUCKETS + 1U) * sizeof(uint32_t));
        spawn_threads(th, nthreads, worker_s6_scatter, args, sizeof(ThrArg));
        spawn_threads(th, nthreads, worker_sort_buckets, args, sizeof(ThrArg));

        S6_HITS_N = 0;
        atomic_store_explicit(&S_OVERFLOW, 0, memory_order_relaxed);
        S_NEXT_I = 0;
        spawn_threads(th, nthreads, worker_s6_probe, args, sizeof(ThrArg));
        if (atomic_load_explicit(&S_OVERFLOW, memory_order_relaxed)) fail_msg(2, "S6_HITS overflow");
        munmap(S_KEYS, kbytes);
        S_KEYS = NULL;

        if (S6_HITS_N > 0 && !stop_requested()) {
            if (S6_HITS_N > 1) qsort(S6_HITS, S6_HITS_N, sizeof(S6Hit), cmp_s6hit);
            spawn_threads(th, nthreads, worker_s6_verify, args, sizeof(ThrArg));
        }
    }
    free(S6_HITS); S6_HITS = NULL;
    free(S_DIR); S_DIR = NULL;
    free(S_CUR); S_CUR = NULL;
}

/* ------------------------------------------------------------------------- */
/* Orbit-reduced w = 7 (3 + 4 batched radix-sorted exact base-p, all p <=19) */
/* ------------------------------------------------------------------------- */

typedef struct {
    uint64_t key;
    int x0, c1, c2, c3;
    uint8_t a1, a2, a3;
} S7Hit;

static S7Hit *S7_HITS = NULL;
static size_t S7_HITS_N = 0, S7_HITS_CAP = 0;
static uint64_t *S7_DIR = NULL;
static uint64_t *S7_CUR = NULL;
static int S7_NEXT_O = 0;
static int S7_I_LO = 0, S7_I_HI = 0;

static int cmp_s7hit(const void *pa, const void *pb) {
    uint64_t a = ((const S7Hit *)pa)->key;
    uint64_t b = ((const S7Hit *)pb)->key;
    return (a < b) ? -1 : (a > b);
}

static void *worker_s7_count_b3(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    uint64_t *loc = (uint64_t *)calloc(S_NBUCKETS, sizeof(uint64_t));
    if (!loc) _exit(2);
    if (S_USE_NIB) {
        for (int i = S7_I_LO + a->tid; i < S7_I_HI && !stop_requested(); i += a->nthreads) {
            uint64_t i0 = NIB_C0[i][1], i1 = NIB_C1[i][1];
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    uint64_t t0 = nib_add(i0, NIB_C0[j][aj]);
                    uint64_t t1 = nib_add(i1, NIB_C1[j][aj]);
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            uint64_t key;
                            if (nib_canon_last_key(nib_add(t0, NIB_C0[k][ak]),
                                                   nib_add(t1, NIB_C1[k][ak]), &key)) {
                                loc[key >> S_SHIFT]++;
                            }
                        }
                    }
                }
            }
        }
    } else {
        uint8_t s1[MAX_RHO], s2[MAX_RHO];
        for (int i = S7_I_LO + a->tid; i < S7_I_HI && !stop_requested(); i += a->nthreads) {
            const uint8_t *vi = col_scaled_ptr(i, 1);
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    byte_vec_add(s1, vi, col_scaled_ptr(j, aj));
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            byte_vec_add(s2, s1, col_scaled_ptr(k, ak));
                            uint64_t key;
                            if (byte_canon_last_key(s2, &key, NULL)) loc[key >> S_SHIFT]++;
                        }
                    }
                }
            }
        }
    }
    pthread_mutex_lock(&S_LOCK);
    for (uint32_t b = 0; b < S_NBUCKETS; b++) {
        if (S7_DIR[b + 1U] > UINT64_MAX - loc[b]) {
            fprintf(stderr, "engine_sort fatal: weight-7 bucket count overflow\n");
            fflush(stderr);
            _exit(2);
        }
        S7_DIR[b + 1U] += loc[b];
    }
    pthread_mutex_unlock(&S_LOCK);
    free(loc);
    return NULL;
}

static void *worker_s7_scatter_b3(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    if (S_USE_NIB) {
        for (int i = S7_I_LO + a->tid; i < S7_I_HI && !stop_requested(); i += a->nthreads) {
            uint64_t i0 = NIB_C0[i][1], i1 = NIB_C1[i][1];
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    uint64_t t0 = nib_add(i0, NIB_C0[j][aj]);
                    uint64_t t1 = nib_add(i1, NIB_C1[j][aj]);
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            uint64_t key;
                            if (nib_canon_last_key(nib_add(t0, NIB_C0[k][ak]),
                                                   nib_add(t1, NIB_C1[k][ak]), &key)) {
                                uint32_t b = (uint32_t)(key >> S_SHIFT);
                                uint64_t pos = __atomic_fetch_add(&S7_CUR[b], 1ULL, __ATOMIC_RELAXED);
                                S_KEYS[pos] = key;
                            }
                        }
                    }
                }
            }
        }
    } else {
        uint8_t s1[MAX_RHO], s2[MAX_RHO];
        for (int i = S7_I_LO + a->tid; i < S7_I_HI && !stop_requested(); i += a->nthreads) {
            const uint8_t *vi = col_scaled_ptr(i, 1);
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    byte_vec_add(s1, vi, col_scaled_ptr(j, aj));
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            byte_vec_add(s2, s1, col_scaled_ptr(k, ak));
                            uint64_t key;
                            if (byte_canon_last_key(s2, &key, NULL)) {
                                uint32_t b = (uint32_t)(key >> S_SHIFT);
                                uint64_t pos = __atomic_fetch_add(&S7_CUR[b], 1ULL, __ATOMIC_RELAXED);
                                S_KEYS[pos] = key;
                            }
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

static void *worker_sort_buckets_u64(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    for (uint32_t b = (uint32_t)a->tid; b < S_NBUCKETS && !stop_requested(); b += (uint32_t)a->nthreads) {
        uint64_t lo = S7_DIR[b], hi = S7_DIR[b + 1U];
        if (hi - lo > 1ULL) qsort_u64_rec(S_KEYS + lo, (size_t)(hi - lo));
    }
    return NULL;
}

typedef struct {
    uint64_t key;
    uint32_t b;
    uint64_t lo, hi;
    int x0, c1, c2, c3;
    uint8_t a1, a2, a3;
} S7Pipe;

static inline void s7_stage2_finish(const S7Pipe *it) {
    if (it->lo < it->hi && bsearch_u64_range_u64(S_KEYS, it->lo, it->hi, it->key)) {
        pthread_mutex_lock(&S_LOCK);
        if (S7_HITS_N < S7_HITS_CAP) {
            S7_HITS[S7_HITS_N++] = (S7Hit){it->key, it->x0, it->c1, it->c2, it->c3, it->a1, it->a2, it->a3};
        } else {
            atomic_store_explicit(&S_OVERFLOW, 1, memory_order_relaxed);
        }
        pthread_mutex_unlock(&S_LOCK);
    }
}

static inline void s7_submit(S7Pipe *p1, uint32_t *h1, uint32_t *c1_p,
                             S7Pipe *p2, uint32_t *h2, uint32_t *c2_p,
                             uint64_t key, int x0, int c1, int c2, int c3,
                             uint8_t a1, uint8_t a2, uint8_t a3) {
    uint32_t b = (uint32_t)(key >> S_SHIFT);
    __builtin_prefetch(&S7_DIR[b], 0, 1);
    if (*c1_p == S_PIPE_N) {
        S7Pipe item = p1[*h1];
        item.lo = S7_DIR[item.b];
        item.hi = S7_DIR[item.b + 1U];
        if (item.lo < item.hi) {
            uint64_t mid = item.lo + ((item.hi - item.lo) >> 1);
            __builtin_prefetch(&S_KEYS[mid], 0, 1);
        }
        if (*c2_p == S_PIPE_N) s7_stage2_finish(&p2[*h2]);
        else (*c2_p)++;
        p2[*h2] = item;
        *h2 = (*h2 + 1U) & S_PIPE_MASK;
    } else {
        (*c1_p)++;
    }
    p1[*h1] = (S7Pipe){key, b, 0, 0, x0, c1, c2, c3, a1, a2, a3};
    *h1 = (*h1 + 1U) & S_PIPE_MASK;
}

static void *worker_s7_probe_lhs4(void *varg) {
    (void)varg;
    S7Pipe p1[S_PIPE_N], p2[S_PIPE_N];
    uint32_t h1 = 0, c1_p = 0, h2 = 0, c2_p = 0;
    uint8_t s1[MAX_RHO], s2[MAX_RHO], s3[MAX_RHO];

    for (;;) {
        if (stop_requested()) break;
        int oi = __atomic_fetch_add(&S7_NEXT_O, 1, __ATOMIC_RELAXED);
        if (oi >= NUM_ORBITS) break;
        int x0 = ORB_START[oi];
        if (S_USE_NIB) {
            uint64_t x00 = NIB_C0[x0][1], x01 = NIB_C1[x0][1];
            for (int c1 = x0 + 1; c1 < N_COLS - 2 && !stop_requested(); c1++) {
                for (int a1 = 1; a1 < P; a1++) {
                    uint64_t s10 = nib_add(x00, NIB_C0[c1][a1]);
                    uint64_t s11 = nib_add(x01, NIB_C1[c1][a1]);
                    for (int c2 = c1 + 1; c2 < N_COLS - 1; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            uint64_t s20 = nib_add(s10, NIB_C0[c2][a2]);
                            uint64_t s21 = nib_add(s11, NIB_C1[c2][a2]);
                            for (int c3 = c2 + 1; c3 < N_COLS; c3++) {
                                for (int a3 = 1; a3 < P; a3++) {
                                    uint64_t key;
                                    if (!nib_canon_last_key(nib_add(s20, NIB_C0[c3][a3]),
                                                            nib_add(s21, NIB_C1[c3][a3]), &key)) continue;
                                    s7_submit(p1, &h1, &c1_p, p2, &h2, &c2_p, key, x0, c1, c2, c3,
                                              (uint8_t)a1, (uint8_t)a2, (uint8_t)a3);
                                }
                            }
                        }
                    }
                }
            }
        } else {
            const uint8_t *v0 = col_scaled_ptr(x0, 1);
            for (int c1 = x0 + 1; c1 < N_COLS - 2 && !stop_requested(); c1++) {
                for (int a1 = 1; a1 < P; a1++) {
                    byte_vec_add(s1, v0, col_scaled_ptr(c1, a1));
                    for (int c2 = c1 + 1; c2 < N_COLS - 1; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            byte_vec_add(s2, s1, col_scaled_ptr(c2, a2));
                            for (int c3 = c2 + 1; c3 < N_COLS; c3++) {
                                for (int a3 = 1; a3 < P; a3++) {
                                    byte_vec_add(s3, s2, col_scaled_ptr(c3, a3));
                                    uint64_t key;
                                    if (!byte_canon_last_key(s3, &key, NULL)) continue;
                                    s7_submit(p1, &h1, &c1_p, p2, &h2, &c2_p, key, x0, c1, c2, c3,
                                              (uint8_t)a1, (uint8_t)a2, (uint8_t)a3);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    uint32_t pos1 = (h1 + S_PIPE_N - c1_p) & S_PIPE_MASK;
    while (c1_p--) {
        S7Pipe item = p1[pos1];
        item.lo = S7_DIR[item.b];
        item.hi = S7_DIR[item.b + 1U];
        if (c2_p == S_PIPE_N) s7_stage2_finish(&p2[h2]);
        else c2_p++;
        p2[h2] = item;
        h2 = (h2 + 1U) & S_PIPE_MASK;
        pos1 = (pos1 + 1U) & S_PIPE_MASK;
    }
    uint32_t pos2 = (h2 + S_PIPE_N - c2_p) & S_PIPE_MASK;
    while (c2_p--) {
        s7_stage2_finish(&p2[pos2]);
        pos2 = (pos2 + 1U) & S_PIPE_MASK;
    }
    return NULL;
}

static inline void s7_verify_key(uint64_t key, int i, int j, int k, int aj, int ak) {
    size_t lo = 0, hi = S7_HITS_N;
    while (lo < hi) {
        size_t mid = lo + ((hi - lo) >> 1);
        if (S7_HITS[mid].key < key) lo = mid + 1U;
        else hi = mid;
    }
    while (lo < S7_HITS_N && S7_HITS[lo].key == key) {
        const S7Hit *h = &S7_HITS[lo];
        int wc[7] = {h->x0, h->c1, h->c2, h->c3, i, j, k};
        int wv[7];
        wv[0] = 1; wv[1] = h->a1; wv[2] = h->a2; wv[3] = h->a3;
        for (int lam = 1; lam < P; lam++) {
            wv[4] = lam;
            wv[5] = (aj * lam) % P;
            wv[6] = (ak * lam) % P;
            if (record_word_working(wc, wv, 7, 7)) break;
        }
        lo++;
    }
}

static void *worker_s7_verify_b3(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    if (S_USE_NIB) {
        for (int i = S7_I_LO + a->tid; i < S7_I_HI && !stop_requested(); i += a->nthreads) {
            uint64_t i0 = NIB_C0[i][1], i1 = NIB_C1[i][1];
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    uint64_t t0 = nib_add(i0, NIB_C0[j][aj]);
                    uint64_t t1 = nib_add(i1, NIB_C1[j][aj]);
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            uint64_t key;
                            if (!nib_canon_last_key(nib_add(t0, NIB_C0[k][ak]),
                                                    nib_add(t1, NIB_C1[k][ak]), &key)) continue;
                            s7_verify_key(key, i, j, k, aj, ak);
                        }
                    }
                }
            }
        }
    } else {
        uint8_t s1[MAX_RHO], s2[MAX_RHO];
        for (int i = S7_I_LO + a->tid; i < S7_I_HI && !stop_requested(); i += a->nthreads) {
            const uint8_t *vi = col_scaled_ptr(i, 1);
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    byte_vec_add(s1, vi, col_scaled_ptr(j, aj));
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            byte_vec_add(s2, s1, col_scaled_ptr(k, ak));
                            uint64_t key;
                            if (!byte_canon_last_key(s2, &key, NULL)) continue;
                            s7_verify_key(key, i, j, k, aj, ak);
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_orb_sort_w7(int nthreads) {
    if (N_COLS >= 3) {
        uint64_t a = (uint64_t)N_COLS;
        uint64_t b = (uint64_t)(N_COLS - 1);
        uint64_t c = (uint64_t)(N_COLS - 2);
        if ((a % 2U) == 0U) a /= 2U; else b /= 2U;
        if ((a % 3U) == 0U) a /= 3U; else if ((b % 3U) == 0U) b /= 3U; else c /= 3U;
        uint64_t scale = (uint64_t)(P - 1) * (uint64_t)(P - 1);
        uint64_t cap = (uint64_t)MAX_SORT_W7_KEYS;
        uint64_t sz_cap = (uint64_t)(SIZE_MAX / sizeof(uint64_t));
        if (sz_cap < cap) cap = sz_cap;
        int over = 0;
        uint64_t prod = a;
        if (prod > cap || (b != 0U && prod > cap / b)) over = 1;
        else prod *= b;
        if (!over) {
            if (c != 0U && prod > cap / c) over = 1;
            else prod *= c;
        }
        if (!over && scale != 0U && prod > cap / scale) over = 1;
        if (over) {
            fprintf(stderr, "engine_sort error: weight-7 B_3 capacity exceeded (max_b3 > MAX_SORT_W7_KEYS=%llu)\n",
                    (unsigned long long)MAX_SORT_W7_KEYS);
            fflush(stderr);
            exit(2);
        }
    }
    run_orb_sort_w6(nthreads);
    if (stop_requested()) return;

    S_USE_NIB = ((P == 5 || P == 7) && RHO <= 32) ? 1 : 0;

    uint64_t max_k = POW_P[K_PACK];
    unsigned bits = 0;
    uint64_t tmp = max_k;
    while (tmp > 0) { tmp >>= 1; bits++; }
    S_SHIFT = (bits > 22U) ? (bits - 22U) : 0U;
    S_NBUCKETS = (uint32_t)((max_k >> S_SHIFT) + 2U);

    S7_DIR = (uint64_t *)malloc(((size_t)S_NBUCKETS + 1U) * sizeof(uint64_t));
    S7_CUR = (uint64_t *)malloc(((size_t)S_NBUCKETS + 1U) * sizeof(uint64_t));
    S7_HITS_CAP = 20000000U;
    S7_HITS = (S7Hit *)malloc(S7_HITS_CAP * sizeof(S7Hit));
    if (!S7_DIR || !S7_CUR || !S7_HITS) fail_msg(2, "OOM S7");

    uint64_t batch_cap = 260000000ULL; /* <= 2.08 GB per pass */
    int i_cur = 0;
    while (i_cur < N_COLS - 2 && !stop_requested()) {
        int lo = i_cur;
        uint64_t acc = 0;
        while (i_cur < N_COLS - 2) {
            uint64_t rem = (uint64_t)(N_COLS - i_cur - 1);
            uint64_t add = (rem * (rem > 0 ? rem - 1 : 0) / 2ULL) * (uint64_t)((P - 1) * (P - 1));
            if (i_cur > lo && acc + add > batch_cap) break;
            acc += add;
            i_cur++;
        }
        S7_I_LO = lo;
        S7_I_HI = i_cur;
        memset(S7_DIR, 0, ((size_t)S_NBUCKETS + 1U) * sizeof(uint64_t));

        pthread_t th[16];
        ThrArg args[16];
        for (int t = 0; t < nthreads; t++) args[t] = (ThrArg){t, nthreads, 7};
        spawn_threads(th, nthreads, worker_s7_count_b3, args, sizeof(ThrArg));
        for (uint32_t b = 1; b <= S_NBUCKETS; b++) {
            if (S7_DIR[b] > UINT64_MAX - S7_DIR[b - 1]) fail_msg(2, "weight-7 prefix sum overflow");
            S7_DIR[b] += S7_DIR[b - 1];
        }
        uint64_t total = S7_DIR[S_NBUCKETS];
        if (total == 0) continue;
        if (total > MAX_SORT_W7_KEYS || total > (uint64_t)(SIZE_MAX / sizeof(uint64_t))) {
            fail_msg(2, "weight-7 table count exceeds MAX_SORT_W7_KEYS");
        }
        size_t kbytes = (size_t)total * sizeof(uint64_t);
        S_KEYS = (uint64_t *)mmap(NULL, kbytes, PROT_READ | PROT_WRITE,
                                  MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (S_KEYS == MAP_FAILED) fail_msg(2, "mmap S_KEYS w7 failed");
#ifdef MADV_HUGEPAGE
        madvise(S_KEYS, kbytes, MADV_HUGEPAGE);
#endif
        memcpy(S7_CUR, S7_DIR, ((size_t)S_NBUCKETS + 1U) * sizeof(uint64_t));
        spawn_threads(th, nthreads, worker_s7_scatter_b3, args, sizeof(ThrArg));
        spawn_threads(th, nthreads, worker_sort_buckets_u64, args, sizeof(ThrArg));

        S7_HITS_N = 0;
        atomic_store_explicit(&S_OVERFLOW, 0, memory_order_relaxed);
        S7_NEXT_O = 0;
        spawn_threads(th, nthreads, worker_s7_probe_lhs4, args, sizeof(ThrArg));
        if (atomic_load_explicit(&S_OVERFLOW, memory_order_relaxed)) fail_msg(2, "S7_HITS overflow");
        munmap(S_KEYS, kbytes);
        S_KEYS = NULL;

        if (S7_HITS_N > 0 && !stop_requested()) {
            if (S7_HITS_N > 1) qsort(S7_HITS, S7_HITS_N, sizeof(S7Hit), cmp_s7hit);
            spawn_threads(th, nthreads, worker_s7_verify_b3, args, sizeof(ThrArg));
        }
    }
    free(S7_HITS); S7_HITS = NULL;
    free(S7_DIR); S7_DIR = NULL;
    free(S7_CUR); S7_CUR = NULL;
}

/* ------------------------------------------------------------------------- */
/* Orbit sorting helper and main                                             */
/* ------------------------------------------------------------------------- */

typedef struct {
    int size;
    int *members;
} OrbTmp;

static int cmp_orb_desc(const void *pa, const void *pb) {
    const OrbTmp *a = (const OrbTmp *)pa, *b = (const OrbTmp *)pb;
    if (a->size != b->size) return b->size - a->size;
    return a->members[0] - b->members[0];
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <job_file> <max_w> [--threads T] [--check-triorth] [--stop-on-first]\n", argv[0]);
        return 1;
    }
    const char *job_path = argv[1];
    uint64_t u_w = 0;
    if (!parse_u64_strict(argv[2], (uint64_t)MAX_W_LIM, &u_w) || u_w < 1U) {
        fail_msg(1, "max_w out of range");
    }
    int max_w = (int)u_w;
    int nthreads = 1;
    int check_triorth = 0;
    int seen_threads = 0, seen_triorth = 0, seen_stop = 0;
    for (int i = 3; i < argc; i++) {
        if (strcmp(argv[i], "--threads") == 0) {
            if (seen_threads) fail_msg(1, "duplicate --threads flag");
            if (i + 1 >= argc) fail_msg(1, "missing value for --threads");
            uint64_t u_t = 0;
            if (!parse_u64_strict(argv[++i], 16U, &u_t) || u_t < 1U) {
                fail_msg(1, "invalid --threads value (expected 1..16)");
            }
            nthreads = (int)u_t;
            seen_threads = 1;
        } else if (strcmp(argv[i], "--check-triorth") == 0) {
            if (seen_triorth) fail_msg(1, "duplicate --check-triorth flag");
            check_triorth = 1;
            seen_triorth = 1;
        } else if (strcmp(argv[i], "--stop-on-first") == 0) {
            if (seen_stop) fail_msg(1, "duplicate --stop-on-first flag");
            STOP_ON_FIRST = 1;
            seen_stop = 1;
        } else {
            fail_msg(1, "unknown argument");
        }
    }

    TokReader tr;
    reader_load(&tr, job_path);

    char kind[32];
    if (!reader_next_tok(&tr, kind, sizeof(kind))) fail_msg(2, "empty job file");

    uint8_t *g0_orig = NULL;
    uint8_t *g1_orig = NULL;
    int *s_set = NULL;
    int *full_to_k = NULL;
    int *keep_orig = NULL;

    if (strcmp(kind, "RM") == 0) {
        IS_RM = 1;
        P = reader_next_int(&tr, 3U, (uint64_t)MAX_P, "bad RM prime p");
        if (!is_supported_prime(P)) fail_msg(2, "unsupported prime p");
        M_DIM = reader_next_int(&tr, 1U, (uint64_t)MAX_M, "bad RM m");
        R_DEG = reader_next_int(&tr, 0U, (uint64_t)(M_DIM * (P - 1)), "bad RM r");
        for (int a = 1; a < P; a++) INV_P[a] = modinv(a, P);

        char stag[16];
        if (!reader_next_tok(&tr, stag, sizeof(stag)) || strcmp(stag, "S") != 0) {
            fail_msg(2, "missing S line");
        }
        uint8_t *H = build_rm_revdeg(P, M_DIM, R_DEG, &DIM_H, &N_FULL);
        K_PUNC = reader_next_int(&tr, 0U, (uint64_t)(DIM_H - 1), "bad K_PUNC");
        if (K_PUNC >= N_FULL) fail_msg(2, "K_PUNC >= N_FULL");

        if (check_triorth) check_triorthogonality(H, DIM_H, N_FULL, P, nthreads);

        int *s_cols = (int *)malloc((size_t)(K_PUNC ? K_PUNC : 1) * sizeof(int));
        s_set = (int *)calloc((size_t)N_FULL, sizeof(int));
        if (!s_cols || !s_set) fail_msg(2, "OOM S");
        for (int i = 0; i < K_PUNC; i++) {
            int c1 = reader_next_int(&tr, 1U, (uint64_t)N_FULL, "invalid S entry");
            if (s_set[c1 - 1]) fail_msg(2, "duplicate S entry");
            s_cols[i] = c1 - 1;
            s_set[c1 - 1] = 1;
        }

        RHO = DIM_H - K_PUNC;
        N_COLS = N_FULL - K_PUNC;
        if (RHO <= 0 || RHO > MAX_RHO || N_COLS > MAX_N) fail_msg(2, "RHO or N_COLS out of bounds");

        full_to_k = (int *)malloc((size_t)N_FULL * sizeof(int));
        keep_orig = (int *)malloc((size_t)N_COLS * sizeof(int));
        if (!full_to_k || !keep_orig) fail_msg(2, "OOM keep maps");
        int ki = 0;
        for (int c = 0; c < N_FULL; c++) {
            if (!s_set[c]) {
                full_to_k[c] = ki;
                keep_orig[ki] = c;
                ORIG_LABEL[ki] = c + 1;
                ki++;
            } else {
                full_to_k[c] = -1;
            }
        }

        shorten_left_kernel(H, DIM_H, N_FULL, s_cols, K_PUNC, keep_orig, N_COLS, P, &g1_orig, &g0_orig);
        free(s_cols);
        free(H);
        printf("input RM p=%d m=%d r=%d N=%d dim=%d k=%d n=%d rho=%d max_w=%d\n",
               P, M_DIM, R_DEG, N_FULL, DIM_H, K_PUNC, N_COLS, RHO, max_w);
    } else if (strcmp(kind, "MAT") == 0) {
        IS_RM = 0;
        P = reader_next_int(&tr, 3U, (uint64_t)MAX_P, "bad MAT prime p");
        if (!is_supported_prime(P)) fail_msg(2, "unsupported prime p");
        RHO = reader_next_int(&tr, 1U, (uint64_t)MAX_RHO, "bad MAT rho");
        N_COLS = reader_next_int(&tr, 1U, (uint64_t)MAX_N, "bad MAT n");
        for (int a = 1; a < P; a++) INV_P[a] = modinv(a, P);
        g0_orig = (uint8_t *)malloc((size_t)RHO * (size_t)N_COLS);
        if (!g0_orig) fail_msg(2, "OOM MAT");
        for (int r = 0; r < RHO; r++) {
            for (int c = 0; c < N_COLS; c++) {
                int v = reader_next_int(&tr, 0U, (uint64_t)(P - 1), "bad MAT entry");
                g0_orig[(size_t)r * (size_t)N_COLS + (size_t)c] = (uint8_t)v;
            }
        }
        for (int c = 0; c < N_COLS; c++) ORIG_LABEL[c] = c + 1;
        printf("input MAT p=%d rho=%d n=%d max_w=%d\n", P, RHO, N_COLS, max_w);
    } else {
        fail_msg(2, "unknown input kind");
    }

    uint8_t *g0_bwd = (uint8_t *)malloc((size_t)RHO * (size_t)N_COLS);
    int piv_cols[MAX_RHO];
    if (!g0_bwd) fail_msg(2, "OOM g0_bwd");
    memcpy(g0_bwd, g0_orig, (size_t)RHO * (size_t)N_COLS);
    int rk0 = rref_backward(g0_bwd, RHO, N_COLS, P, piv_cols);
    if (IS_RM && rk0 != RHO) fail_msg(2, "G0 is rank-deficient");
    RHO = rk0;

    char tok[32];
    int **gen_perms_k = NULL;
    if (reader_next_tok(&tr, tok, sizeof(tok))) {
        if (strcmp(tok, "G") != 0) fail_msg(2, "expected G token");
        NUM_GENS = reader_next_int(&tr, 1U, 32U, "bad NUM_GENS");
        gen_perms_k = (int **)malloc((size_t)NUM_GENS * sizeof(int *));
        if (!gen_perms_k) fail_msg(2, "OOM gen_perms_k");
        for (int g = 0; g < NUM_GENS; g++) {
            char gtag[16];
            if (!reader_next_tok(&tr, gtag, sizeof(gtag)) || strcmp(gtag, "AFF") != 0) {
                fail_msg(2, "expected AFF");
            }
            if (!IS_RM) fail_msg(2, "AFF only valid in RM mode");
            int A[MAX_M][MAX_M], b[MAX_M];
            for (int i = 0; i < M_DIM; i++) {
                for (int j = 0; j < M_DIM; j++) {
                    A[i][j] = reader_next_int(&tr, 0U, (uint64_t)(P - 1), "bad AFF matrix entry");
                }
            }
            for (int i = 0; i < M_DIM; i++) {
                b[i] = reader_next_int(&tr, 0U, (uint64_t)(P - 1), "bad AFF vector entry");
            }
            int *seen_full = (int *)calloc((size_t)N_FULL, sizeof(int));
            int *perm_full = (int *)malloc((size_t)N_FULL * sizeof(int));
            if (!seen_full || !perm_full) fail_msg(2, "OOM AFF perm");
            for (int idx = 0; idx < N_FULL; idx++) {
                int x[MAX_M], t = idx;
                for (int i = 0; i < M_DIM; i++) { x[i] = t % P; t /= P; }
                int dst = 0, pw = 1;
                for (int i = 0; i < M_DIM; i++) {
                    int y = b[i];
                    for (int j = 0; j < M_DIM; j++) y += A[i][j] * x[j];
                    y %= P;
                    dst += y * pw;
                    pw *= P;
                }
                if (dst < 0 || dst >= N_FULL || seen_full[dst]) fail_msg(2, "AFF is not a bijection");
                seen_full[dst] = 1;
                perm_full[idx] = dst;
            }
            free(seen_full);
            for (int idx = 0; idx < N_FULL; idx++) {
                if (s_set[idx] && !s_set[perm_full[idx]]) fail_msg(2, "AFF does not preserve S");
            }
            int *pk = (int *)malloc((size_t)N_COLS * sizeof(int));
            int *seen_k = (int *)calloc((size_t)N_COLS, sizeof(int));
            if (!pk || !seen_k) fail_msg(2, "OOM pk");
            for (int c = 0; c < N_COLS; c++) {
                int dst_k = full_to_k[perm_full[keep_orig[c]]];
                if (dst_k < 0 || dst_k >= N_COLS || seen_k[dst_k]) fail_msg(2, "AFF does not preserve K");
                seen_k[dst_k] = 1;
                pk[c] = dst_k;
            }
            free(seen_k);
            free(perm_full);
            verify_rowspace_invariance_bwd(g0_orig, g0_bwd, piv_cols, RHO, N_COLS, P, pk);
            gen_perms_k[g] = pk;
        }
        if (reader_next_tok(&tr, tok, sizeof(tok))) fail_msg(2, "trailing junk after G block");
    }
    reader_free(&tr);

    int *perm_ord = (int *)malloc((size_t)N_COLS * sizeof(int));
    if (!perm_ord) fail_msg(2, "OOM perm_ord");
    if (NUM_GENS == 0) {
        for (int c = 0; c < N_COLS; c++) perm_ord[c] = c;
    } else {
        uint8_t *vis = (uint8_t *)calloc((size_t)N_COLS, 1);
        int *stk = (int *)malloc((size_t)N_COLS * sizeof(int));
        int *mem = (int *)malloc((size_t)N_COLS * sizeof(int));
        OrbTmp *otmp = (OrbTmp *)malloc((size_t)N_COLS * sizeof(OrbTmp));
        if (!vis || !stk || !mem || !otmp) fail_msg(2, "OOM orbits");
        NUM_ORBITS = 0;
        int covered = 0;
        for (int s = 0; s < N_COLS; s++) {
            if (vis[s]) continue;
            int sp = 0, mc = 0;
            stk[sp++] = s;
            vis[s] = 1;
            while (sp > 0) {
                int u = stk[--sp];
                mem[mc++] = u;
                for (int g = 0; g < NUM_GENS; g++) {
                    int v = gen_perms_k[g][u];
                    if (!vis[v]) {
                        vis[v] = 1;
                        stk[sp++] = v;
                    }
                }
            }
            for (int i = 1; i < mc; i++) {
                int kv = mem[i], j = i - 1;
                while (j >= 0 && mem[j] > kv) { mem[j + 1] = mem[j]; j--; }
                mem[j + 1] = kv;
            }
            otmp[NUM_ORBITS].size = mc;
            otmp[NUM_ORBITS].members = (int *)malloc((size_t)mc * sizeof(int));
            if (!otmp[NUM_ORBITS].members) fail_msg(2, "OOM orb members");
            memcpy(otmp[NUM_ORBITS].members, mem, (size_t)mc * sizeof(int));
            covered += mc;
            NUM_ORBITS++;
        }
        if (covered != N_COLS) fail_msg(2, "orbit partition failed coverage check");
        if (NUM_ORBITS > 1) qsort(otmp, (size_t)NUM_ORBITS, sizeof(OrbTmp), cmp_orb_desc);
        memset(IS_LEADER, 0, sizeof(IS_LEADER));
        int pos = 0;
        for (int o = 0; o < NUM_ORBITS; o++) {
            ORB_START[o] = pos;
            ORB_SIZE[o] = otmp[o].size;
            IS_LEADER[pos] = 1;
            for (int j = 0; j < otmp[o].size; j++) perm_ord[pos++] = otmp[o].members[j];
            free(otmp[o].members);
        }
        free(otmp);
        free(stk);
        free(mem);
        free(vis);
        for (int g = 0; g < NUM_GENS; g++) free(gen_perms_k[g]);
        free(gen_perms_k);
        printf("GROUP gens=%d orbits=%d covered=%d\n", NUM_GENS, NUM_ORBITS, covered);
    }

    size_t g0_bytes = (size_t)RHO * (size_t)N_COLS;
    G0_RAW = (uint8_t *)malloc(g0_bytes ? g0_bytes : 1U);
    if (!G0_RAW) fail_msg(2, "OOM G0_RAW");
    for (int c = 0; c < N_COLS; c++) COL_LABEL[c] = ORIG_LABEL[perm_ord[c]];
    for (int r = 0; r < RHO; r++) {
        for (int c = 0; c < N_COLS; c++) {
            G0_RAW[(size_t)r * (size_t)N_COLS + (size_t)c] = g0_bwd[(size_t)r * (size_t)N_COLS + (size_t)perm_ord[c]];
        }
    }
    if (IS_RM && g1_orig && K_PUNC > 0) {
        G1_RAW = (uint8_t *)malloc((size_t)K_PUNC * (size_t)N_COLS);
        if (!G1_RAW) fail_msg(2, "OOM G1_RAW");
        for (int r = 0; r < K_PUNC; r++) {
            for (int c = 0; c < N_COLS; c++) {
                G1_RAW[(size_t)r * (size_t)N_COLS + (size_t)c] = g1_orig[(size_t)r * (size_t)N_COLS + (size_t)perm_ord[c]];
            }
        }
    }
    free(perm_ord);
    free(g0_bwd);
    free(g0_orig);
    free(g1_orig);
    free(s_set);
    free(full_to_k);
    free(keep_orig);

    init_pack_tables();

    /* Deterministic unimodular row-mixing when RHO > K_PACK so RREF unit pivots do not
     * vanish on the K_PACK-digit suffix. G0_RAW stays unmixed for exact verification. */
    uint8_t *g0_mix = (uint8_t *)malloc(g0_bytes ? g0_bytes : 1U);
    if (!g0_mix) fail_msg(2, "OOM g0_mix");
    if (g0_bytes > 0) memcpy(g0_mix, G0_RAW, g0_bytes);
    if (RHO > K_PACK) {
        for (int r = 1; r < RHO; r++) {
            uint8_t *dr = g0_mix + (size_t)r * (size_t)N_COLS;
            for (int s = 0; s < r; s++) {
                int coef = 1 + ((r * 31 + s * 17) % (P - 1));
                const uint8_t *sr = g0_mix + (size_t)s * (size_t)N_COLS;
                for (int c = 0; c < N_COLS; c++) dr[c] = (uint8_t)((dr[c] + coef * sr[c]) % P);
            }
        }
        for (int r = RHO - 2; r >= 0; r--) {
            uint8_t *dr = g0_mix + (size_t)r * (size_t)N_COLS;
            for (int s = r + 1; s < RHO; s++) {
                int coef = 1 + ((r * 13 + s * 29) % (P - 1));
                const uint8_t *sr = g0_mix + (size_t)s * (size_t)N_COLS;
                for (int c = 0; c < N_COLS; c++) dr[c] = (uint8_t)((dr[c] + coef * sr[c]) % P);
            }
        }
        for (int r = 1; r < RHO; r++) {
            uint8_t *dr = g0_mix + (size_t)r * (size_t)N_COLS;
            for (int s = 0; s < r; s++) {
                int coef = 1 + ((r * 7 + s * 41) % (P - 1));
                const uint8_t *sr = g0_mix + (size_t)s * (size_t)N_COLS;
                for (int c = 0; c < N_COLS; c++) dr[c] = (uint8_t)((dr[c] + coef * sr[c]) % P);
            }
        }
    }

    size_t scaled_bytes = (size_t)N_COLS * (size_t)P * (size_t)(RHO ? RHO : 1);
    COL_SCALED = (uint8_t *)calloc(scaled_bytes ? scaled_bytes : 1U, 1);
    if (!COL_SCALED) fail_msg(2, "OOM COL_SCALED");
    for (int c = 0; c < N_COLS; c++) {
        for (int a = 1; a < P; a++) {
            uint8_t *dst = COL_SCALED + ((size_t)c * (size_t)P + (size_t)a) * (size_t)RHO;
            for (int r = 0; r < RHO; r++) {
                dst[r] = (uint8_t)((g0_mix[(size_t)r * (size_t)N_COLS + (size_t)c] * a) % P);
            }
        }
    }

    if ((P == 5 || P == 7) && RHO <= 32) {
        NIB_ADD_BIAS = 0x1111111111111111ULL * (uint64_t)(8 - P);
        for (int c = 0; c < N_COLS; c++) {
            for (int a = 1; a < P; a++) {
                uint64_t w0 = 0, w1 = 0;
                for (int r = 0; r < RHO; r++) {
                    uint64_t v = (uint64_t)((g0_mix[(size_t)r * (size_t)N_COLS + (size_t)c] * a) % P);
                    if (r < 16) w0 |= v << (r * 4);
                    else w1 |= v << ((r - 16) * 4);
                }
                NIB_C0[c][a] = w0;
                NIB_C1[c][a] = w1;
            }
        }
    }
    free(g0_mix);

    if (NUM_GENS == 0) {
        if (max_w > 6) fail_msg(2, "full no-symmetry mode supports max_w <= 6");
        run_full_sort(max_w);
    } else if (max_w <= 5) {
        run_orb_sort_w5(max_w, nthreads);
    } else if (max_w == 6) {
        run_orb_sort_w6(nthreads);
    } else if (max_w == 7) {
        run_orb_sort_w7(nthreads);
    } else {
        fail_msg(2, "unsupported max_w in orbit mode");
    }

    size_t uniq = 0;
    if (WORDS_N > 0) {
        if (WORDS_N > 1) qsort(WORDS, WORDS_N, sizeof(Word), cmp_word);
        uniq = 1;
        for (size_t i = 1; i < WORDS_N; i++) {
            if (cmp_word(&WORDS[i], &WORDS[uniq - 1]) != 0) WORDS[uniq++] = WORDS[i];
        }
    }

    if (NUM_GENS == 0) {
        uint64_t A[MAX_W_LIM + 1] = {0};
        for (size_t i = 0; i < uniq; i++) A[WORDS[i].w] += (uint64_t)(P - 1);
        for (int w = 1; w <= max_w; w++) printf("A %d %" PRIu64 "\n", w, A[w]);
    } else {
        printf("ORBIT_CERT max_w=%d orbits=%d found_canonical=%zu min_w=%d zero_below_or_eq=%d\n",
               max_w, NUM_ORBITS, uniq, uniq > 0 ? WORDS[0].w : 0, uniq == 0 ? 1 : 0);
    }
    for (size_t i = 0; i < uniq; i++) {
        printf("W %d", WORDS[i].w);
        for (int j = 0; j < WORDS[i].w; j++) printf(" %d:%d", WORDS[i].col[j], WORDS[i].val[j]);
        if (WORDS[i].logical_nz >= 0) printf(" logical_nz=%d", WORDS[i].logical_nz);
        printf("\n");
    }
    printf("RESULT ok\n");
    finish_stdout();
    free(COL_SCALED);
    free(G0_RAW);
    free(G1_RAW);
    free(WORDS);
    return 0;
}
