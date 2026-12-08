/* Phase 5 Engine A (Hash / Bloom-Hash MITM) for exact certification of punctured
 * Reed-Muller triorthogonal codes over F_p (p in {3, 5, 7, 11, 13, 17, 19}), with
 * optional AGL(m, p) orbit-reduction.
 *
 * Independently implemented (distinct from qudit_msd_phase5_engine_sort.c):
 *   - Monomial generation: forward lexicographic exponent order.
 *   - Shortening: forward Gauss-Jordan elimination on S -> G1 (k x n) and G0 (rho x n),
 *     followed by forward RREF on G0.
 *   - Group invariance check: verifies every generator is a bijection on 0..N-1,
 *     maps S -> S and K -> K, preserves rowspace(G0) directly via forward RREF reduction
 *     of G0 * P_g, and verifies disjoint orbit partition covering all n coordinates of K.
 *   - Normalization: scales vectors by the modular inverse of their FIRST nonzero entry.
 *   - Working arithmetic: byte-SWAR (8 mod-p digits/u64, all primes p <= 19) and
 *     specialized 2-word nibble-SWAR (16 digits/u64, p in {5, 7}, rho <= 32).
 *   - Matching: open-addressing exact-key hash tables and multi-pass 6-hash hugepage-backed
 *     Bloom pre-filter + exact re-stream verification for w = 6 (3+3) and w = 7 (3+4).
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

static int IS_RM = 0;
static int P = 0, M_DIM = 0, R_DEG = 0;
static int N_FULL = 0, DIM_H = 0, K_PUNC = 0;
static int RHO = 0, N_COLS = 0;
static int INV_P[24];
static uint8_t MUL_MOD[24][24];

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

/* General byte-SWAR (8 mod-p digits per uint64_t, NW = ceil(RHO/8)) */
static int NW = 0;
static uint64_t REP_128_MINUS_P = 0;
static const uint64_t REP_80 = 0x8080808080808080ULL;
static uint64_t *COL_SWAR = NULL; /* [(c * P + a) * NW + w] */

/* Specialized 2-word nibble-SWAR for p in {5, 7} and RHO <= 32 */
static uint64_t NIB_C0[MAX_N][8], NIB_C1[MAX_N][8];
static uint64_t NIB_ADD_BIAS = 0; /* rep_nibble(8 - P) */

static _Atomic int STOP_FLAG = 0;
static int STOP_ON_FIRST = 0;

static inline int stop_requested(void) {
    return atomic_load_explicit(&STOP_FLAG, memory_order_relaxed);
}

static inline void request_stop(void) {
    atomic_store_explicit(&STOP_FLAG, 1, memory_order_relaxed);
}

static void fail_msg(int code, const char *msg) {
    fprintf(stderr, "engine_hash error: %s\n", msg);
    fflush(stderr);
    exit(code);
}

static void finish_stdout(void) {
    if (ferror(stdout) || fflush(stdout) != 0) {
        fprintf(stderr, "engine_hash fatal: stdout write error\n");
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
            fprintf(stderr, "engine_hash fatal: pthread_create failed (rc=%d, errno=%d)\n", rc, errno);
            fflush(stderr);
            exit(3);
        }
        created++;
    }
    for (int t = 0; t < nthreads; t++) {
        int rc = pthread_join(th[t], NULL);
        if (rc != 0) {
            fprintf(stderr, "engine_hash fatal: pthread_join failed (rc=%d)\n", rc);
            fflush(stderr);
            exit(3);
        }
    }
}

/* ------------------------------------------------------------------------- */
/* Reed-Muller construction, forward Gauss-Jordan shortening, triorth check  */
/* ------------------------------------------------------------------------- */

static int count_monomials(int p, int m, int r) {
    int exp_v[MAX_M] = {0};
    int cnt = 0;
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

static uint8_t *build_rm_lex(int p, int m, int r, int *out_dim, int *out_n) {
    if (m < 1 || m > MAX_M) fail_msg(2, "m out of range");
    if (r < 0 || r > m * (p - 1)) fail_msg(2, "r out of range");
    int n = 1;
    for (int i = 0; i < m; i++) {
        if (n > MAX_N / p) fail_msg(2, "p^m exceeds MAX_N");
        n *= p;
    }
    int dim = count_monomials(p, m, r);
    uint8_t *H = (uint8_t *)malloc((size_t)dim * (size_t)n);
    if (!H) fail_msg(2, "OOM building RM");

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

    int exp_v[MAX_M] = {0};
    int row = 0;
    for (;;) {
        int sum = 0;
        for (int i = 0; i < m; i++) sum += exp_v[i];
        if (sum <= r) {
            uint8_t *dst = H + (size_t)row * (size_t)n;
            for (int c = 0; c < n; c++) {
                int v = 1;
                const uint8_t *x = coords + (size_t)c * (size_t)m;
                for (int i = 0; i < m; i++) {
                    if (exp_v[i]) v = (v * powtab[x[i]][exp_v[i]]) % p;
                }
                dst[c] = (uint8_t)v;
            }
            row++;
        }
        int pos = m - 1;
        while (pos >= 0 && exp_v[pos] == p - 1) {
            exp_v[pos] = 0;
            pos--;
        }
        if (pos < 0) break;
        exp_v[pos]++;
    }
    free(coords);
    *out_dim = dim;
    *out_n = n;
    return H;
}

typedef struct {
    const uint8_t *H;
    int dim, n, p, tid, nthreads;
    uint64_t bad_pairs, bad_triples;
    uint64_t pairs, triples;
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
                for (int j = 0; j < n; j++) {
                    tsum += (uint64_t)prod[j] * (uint64_t)Hc[j];
                }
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
    for (int t = 0; t < nthreads; t++) {
        args[t] = (TriorthArg){H, dim, n, p, t, nthreads, 0, 0, 0, 0};
    }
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

static int rref_forward(uint8_t *M, int rows, int cols, int p, int *piv_cols) {
    int rk = 0;
    for (int c = 0; c < cols && rk < rows; c++) {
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
            for (int j = c; j < cols; j++) rp[j] = (uint8_t)((rp[j] * inv) % p);
        }
        const uint8_t *rp = M + (size_t)rk * (size_t)cols;
        for (int r = 0; r < rows; r++) {
            if (r == rk) continue;
            int f = M[(size_t)r * (size_t)cols + (size_t)c];
            if (!f) continue;
            int mf = p - f;
            uint8_t *rr = M + (size_t)r * (size_t)cols;
            for (int j = c; j < cols; j++) {
                rr[j] = (uint8_t)((rr[j] + mf * rp[j]) % p);
            }
        }
        if (piv_cols) piv_cols[rk] = c;
        rk++;
    }
    return rk;
}

static void verify_rowspace_invariance(const uint8_t *g0_orig, const uint8_t *g0_rref,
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
            const uint8_t *rr = g0_rref + (size_t)pr * (size_t)n;
            for (int c = pc; c < n; c++) {
                row[c] = (uint8_t)((row[c] + mf * rr[c]) % p);
            }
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

    /* Exact raw G0 * v == 0 mod P check */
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
        fprintf(stderr, "engine_hash fatal: word store exceeded MAX_WORDS_STORE (%d)\n", MAX_WORDS_STORE);
        fflush(stderr);
        _exit(2);
    }
    if (WORDS_N == WORDS_CAP) {
        WORDS_CAP = WORDS_CAP ? WORDS_CAP * 2 : 1024;
        if (WORDS_CAP > MAX_WORDS_STORE) WORDS_CAP = MAX_WORDS_STORE;
        WORDS = (Word *)realloc(WORDS, WORDS_CAP * sizeof(Word));
        if (!WORDS) {
            fprintf(stderr, "engine_hash fatal: OOM growing word store\n");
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
/* Vector arithmetic & FIRST-nonzero normalization                           */
/* ------------------------------------------------------------------------- */

static inline uint64_t swar_add(uint64_t a, uint64_t b) {
    uint64_t s = a + b;
    uint64_t hi = (s + REP_128_MINUS_P) & REP_80;
    uint64_t mask = (hi >> 7) * (uint64_t)P;
    return s - mask;
}

static inline void vec_add(uint64_t *dst, const uint64_t *a, const uint64_t *b) {
    for (int w = 0; w < NW; w++) dst[w] = swar_add(a[w], b[w]);
}

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static inline int vec_canon_first(const uint64_t *v, uint64_t *out, uint64_t *out_h) {
    int first_val = 0;
    for (int w = 0; w < NW; w++) {
        if (v[w] != 0) {
            int bit = __builtin_ctzll(v[w]);
            int byte_idx = bit >> 3;
            first_val = (int)((v[w] >> (byte_idx * 8)) & 0xFFU);
            break;
        }
    }
    if (first_val == 0) {
        *out_h = 0;
        return 0;
    }
    int sc = INV_P[first_val];
    uint64_t h = 0x9e3779b97f4a7c15ULL;
    if (sc == 1) {
        for (int w = 0; w < NW; w++) {
            out[w] = v[w];
            h = mix64(h ^ (v[w] + (uint64_t)w * 0x517cc1b727220a95ULL));
        }
    } else {
        const uint8_t *mrow = MUL_MOD[sc];
        for (int w = 0; w < NW; w++) {
            uint64_t x = v[w];
            uint64_t y = ((uint64_t)mrow[x & 0xFFU])
                       | ((uint64_t)mrow[(x >> 8) & 0xFFU] << 8)
                       | ((uint64_t)mrow[(x >> 16) & 0xFFU] << 16)
                       | ((uint64_t)mrow[(x >> 24) & 0xFFU] << 24)
                       | ((uint64_t)mrow[(x >> 32) & 0xFFU] << 32)
                       | ((uint64_t)mrow[(x >> 40) & 0xFFU] << 40)
                       | ((uint64_t)mrow[(x >> 48) & 0xFFU] << 48)
                       | ((uint64_t)mrow[(x >> 56) & 0xFFU] << 56);
            out[w] = y;
            h = mix64(h ^ (y + (uint64_t)w * 0x517cc1b727220a95ULL));
        }
    }
    *out_h = h ? h : 1ULL;
    return 1;
}

/* Specialized 2-word nibble-SWAR for p in {5, 7}, RHO <= 32 */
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
    return nib_add(a4, a2); /* sc == 6 */
}

static inline int nib_canon_first(uint64_t *r0, uint64_t *r1) {
    int first_val = 0;
    if (*r0) {
        int nib = __builtin_ctzll(*r0) >> 2;
        first_val = (int)((*r0 >> (nib * 4)) & 0xFU);
    } else if (*r1) {
        int nib = __builtin_ctzll(*r1) >> 2;
        first_val = (int)((*r1 >> (nib * 4)) & 0xFU);
    } else {
        return 0;
    }
    int sc = INV_P[first_val];
    if (sc != 1) {
        *r0 = nib_scale(*r0, sc);
        *r1 = nib_scale(*r1, sc);
    }
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Full (no-symmetry) exact hash-table MITM (for baselines & unit tests)     */
/* ------------------------------------------------------------------------- */

typedef struct {
    uint8_t sz;
    uint16_t c[4];
    uint8_t a[4];
    uint8_t inv_lead;
} Combo;

typedef struct {
    uint64_t h;
    uint32_t id;
} HSlot;

static Combo *COMBOS = NULL;
static size_t COMBOS_N = 0, COMBOS_CAP = 0;
static Combo *ZERO_COMBOS = NULL;
static size_t ZERO_N = 0, ZERO_CAP = 0;
static HSlot *HT_FULL = NULL;
static size_t HT_FULL_MASK = 0;

static void add_zero_combo(const Combo *cb) {
    if (ZERO_N == ZERO_CAP) {
        ZERO_CAP = ZERO_CAP ? ZERO_CAP * 2 : 64;
        ZERO_COMBOS = (Combo *)realloc(ZERO_COMBOS, ZERO_CAP * sizeof(Combo));
        if (!ZERO_COMBOS) fail_msg(2, "OOM zero combos");
    }
    ZERO_COMBOS[ZERO_N++] = *cb;
}

static uint32_t store_combo(const Combo *cb) {
    if (COMBOS_N == COMBOS_CAP) {
        COMBOS_CAP = COMBOS_CAP ? COMBOS_CAP * 2 : 16384;
        COMBOS = (Combo *)realloc(COMBOS, COMBOS_CAP * sizeof(Combo));
        if (!COMBOS) fail_msg(2, "OOM combos");
    }
    uint32_t id = (uint32_t)COMBOS_N;
    COMBOS[COMBOS_N++] = *cb;
    return id;
}

static void ht_full_init(size_t expected) {
    size_t cap = 1024;
    while (cap < expected * 2) {
        if (cap > (SIZE_MAX >> 2) / sizeof(HSlot)) fail_msg(2, "full HT capacity overflow");
        cap <<= 1;
    }
    HT_FULL = (HSlot *)calloc(cap, sizeof(HSlot));
    if (!HT_FULL) fail_msg(2, "OOM full HT");
    HT_FULL_MASK = cap - 1;
}

static inline void ht_full_insert(uint64_t h, uint32_t id) {
    size_t idx = (size_t)h & HT_FULL_MASK;
    while (HT_FULL[idx].h != 0) idx = (idx + 1) & HT_FULL_MASK;
    HT_FULL[idx].h = h;
    HT_FULL[idx].id = id;
}

static void match_combo_against_ht(const Combo *cb, const uint64_t *sum_vec, int max_w, int do_insert) {
    uint64_t vn[16], h;
    if (!vec_canon_first(sum_vec, vn, &h)) {
        int wc[4], wv[4];
        for (int i = 0; i < cb->sz; i++) {
            wc[i] = cb->c[i];
            wv[i] = cb->a[i];
        }
        record_word_working(wc, wv, cb->sz, max_w);
        add_zero_combo(cb);
        return;
    }
    int first_val = 0;
    for (int w = 0; w < NW; w++) {
        if (sum_vec[w] != 0) {
            int b = __builtin_ctzll(sum_vec[w]) >> 3;
            first_val = (int)((sum_vec[w] >> (b * 8)) & 0xFFU);
            break;
        }
    }
    int mu = INV_P[first_val];
    size_t idx = (size_t)h & HT_FULL_MASK;
    while (HT_FULL[idx].h != 0) {
        if (HT_FULL[idx].h == h) {
            const Combo *ob = &COMBOS[HT_FULL[idx].id];
            if ((int)ob->sz + (int)cb->sz <= max_w) {
                int wc[8], wv[8], cnt = 0;
                for (int i = 0; i < cb->sz; i++) {
                    wc[cnt] = cb->c[i];
                    wv[cnt] = (cb->a[i] * mu) % P;
                    cnt++;
                }
                for (int i = 0; i < ob->sz; i++) {
                    wc[cnt] = ob->c[i];
                    wv[cnt] = (P - ((ob->a[i] * ob->inv_lead) % P)) % P;
                    cnt++;
                }
                record_word_working(wc, wv, cnt, max_w);
            }
        }
        idx = (idx + 1) & HT_FULL_MASK;
    }
    if (do_insert) {
        Combo tmp = *cb;
        tmp.inv_lead = (uint8_t)mu;
        uint32_t id = store_combo(&tmp);
        ht_full_insert(h, id);
    }
}

static void enum_combos_rec(int target_sz, int depth, int start_c, Combo *cb,
                            const uint64_t *cur, int max_w, int do_insert) {
    if (stop_requested()) return;
    if (depth == target_sz) {
        match_combo_against_ht(cb, cur, max_w, do_insert);
        return;
    }
    uint64_t nxt[16];
    int c_end = N_COLS - (target_sz - depth) + 1;
    for (int c = start_c; c < c_end; c++) {
        cb->c[depth] = (uint16_t)c;
        if (depth == 0) {
            cb->a[0] = 1;
            const uint64_t *col = COL_SWAR + ((size_t)c * (size_t)P + 1U) * (size_t)NW;
            enum_combos_rec(target_sz, 1, c + 1, cb, col, max_w, do_insert);
        } else {
            for (int a = 1; a < P; a++) {
                cb->a[depth] = (uint8_t)a;
                const uint64_t *col = COL_SWAR + ((size_t)c * (size_t)P + (size_t)a) * (size_t)NW;
                vec_add(nxt, cur, col);
                enum_combos_rec(target_sz, depth + 1, c + 1, cb, nxt, max_w, do_insert);
            }
        }
    }
}

static uint64_t u64_binom_scaled(int n, int sz, int p) {
    if (sz > n) return 0;
    uint64_t num = 1;
    for (int i = 0; i < sz; i++) {
        uint64_t f = (uint64_t)(n - i);
        if (num > UINT64_MAX / f) fail_msg(2, "full mode combination count overflow");
        num = (num * f) / (uint64_t)(i + 1);
    }
    for (int i = 1; i < sz; i++) {
        uint64_t pm1 = (uint64_t)(p - 1);
        if (num > UINT64_MAX / pm1) fail_msg(2, "full mode combination count overflow");
        num *= pm1;
    }
    return num;
}

static void run_full_no_symmetry(int max_w) {
    int a_max = (max_w + 1) / 2;
    int a_store = max_w / 2;
    uint64_t est = 0;
    for (int sz = 1; sz <= a_store; sz++) {
        uint64_t add = u64_binom_scaled(N_COLS, sz, P);
        if (est > UINT64_MAX - add - 16ULL) fail_msg(2, "full mode HT size overflow");
        est += add + 16ULL;
    }
    if (est > (uint64_t)(SIZE_MAX / 4U)) fail_msg(2, "full mode HT size too large");
    ht_full_init((size_t)est);
    for (int sz = 1; sz <= a_max; sz++) {
        Combo cb;
        memset(&cb, 0, sizeof(cb));
        cb.sz = (uint8_t)sz;
        uint64_t z[16] = {0};
        enum_combos_rec(sz, 0, 0, &cb, z, max_w, sz <= a_store);
    }
    for (size_t x = 0; x < ZERO_N; x++) {
        for (size_t y = x + 1; y < ZERO_N; y++) {
            if ((int)ZERO_COMBOS[x].sz + (int)ZERO_COMBOS[y].sz <= max_w) {
                for (int lam = 1; lam < P; lam++) {
                    int wc[8], wv[8], cnt = 0;
                    for (int i = 0; i < ZERO_COMBOS[x].sz; i++) {
                        wc[cnt] = ZERO_COMBOS[x].c[i];
                        wv[cnt] = ZERO_COMBOS[x].a[i];
                        cnt++;
                    }
                    for (int i = 0; i < ZERO_COMBOS[y].sz; i++) {
                        wc[cnt] = ZERO_COMBOS[y].c[i];
                        wv[cnt] = (ZERO_COMBOS[y].a[i] * lam) % P;
                        cnt++;
                    }
                    record_word_working(wc, wv, cnt, max_w);
                }
            }
        }
    }
    free(HT_FULL); HT_FULL = NULL;
    free(COMBOS); COMBOS = NULL; COMBOS_N = COMBOS_CAP = 0;
    free(ZERO_COMBOS); ZERO_COMBOS = NULL; ZERO_N = ZERO_CAP = 0;
}

/* ------------------------------------------------------------------------- */
/* Orbit-reduced w <= 5 (2 + 3 MITM, general byte-SWAR, all primes p <= 19)  */
/* ------------------------------------------------------------------------- */

#define SINGLETON_C2 0xFFFFU

typedef struct {
    uint64_t h;
    uint16_t c1;
    uint16_t c2; /* SINGLETON_C2 => singleton */
    uint8_t a2;
} OrbSlot;

static OrbSlot *ORB_HT = NULL;
static size_t ORB_HT_MASK = 0;

static void orb_ht_init(size_t expected) {
    size_t cap = 1024;
    while (cap < expected * 2) cap <<= 1;
    ORB_HT = (OrbSlot *)calloc(cap, sizeof(OrbSlot));
    if (!ORB_HT) fail_msg(2, "OOM orb HT");
    ORB_HT_MASK = cap - 1;
}

static inline void orb_ht_insert(uint64_t h, uint16_t c1, uint16_t c2, uint8_t a2) {
    size_t idx = (size_t)h & ORB_HT_MASK;
    while (ORB_HT[idx].h != 0) idx = (idx + 1) & ORB_HT_MASK;
    ORB_HT[idx].h = h;
    ORB_HT[idx].c1 = c1;
    ORB_HT[idx].c2 = c2;
    ORB_HT[idx].a2 = a2;
}

static void probe_orb_ht_w5(const uint64_t *v, const int *lcols, const int *lcoefs, int lcnt, int max_w) {
    uint64_t vn[16], h;
    if (!vec_canon_first(v, vn, &h)) {
        record_word_working(lcols, lcoefs, lcnt, max_w);
        return;
    }
    size_t idx = (size_t)h & ORB_HT_MASK;
    while (ORB_HT[idx].h != 0) {
        if (ORB_HT[idx].h == h) {
            int c1 = (int)ORB_HT[idx].c1;
            int c2 = (int)ORB_HT[idx].c2;
            int a2 = (int)ORB_HT[idx].a2;
            int wc[8], wv[8];
            for (int i = 0; i < lcnt; i++) {
                wc[i] = lcols[i];
                wv[i] = lcoefs[i];
            }
            uint64_t rvec[16];
            if (c2 == (int)SINGLETON_C2) {
                memcpy(rvec, COL_SWAR + ((size_t)c1 * (size_t)P + 1U) * (size_t)NW, (size_t)NW * sizeof(uint64_t));
            } else {
                vec_add(rvec,
                        COL_SWAR + ((size_t)c1 * (size_t)P + 1U) * (size_t)NW,
                        COL_SWAR + ((size_t)c2 * (size_t)P + (size_t)a2) * (size_t)NW);
            }
            uint64_t rn[16], rh;
            if (vec_canon_first(rvec, rn, &rh) && memcmp(vn, rn, (size_t)NW * sizeof(uint64_t)) == 0) {
                int lv0 = 0, rv0 = 0;
                for (int w = 0; w < NW; w++) {
                    if (v[w]) {
                        int b = __builtin_ctzll(v[w]) >> 3;
                        lv0 = (int)((v[w] >> (b * 8)) & 0xFFU);
                        rv0 = (int)((rvec[w] >> (b * 8)) & 0xFFU);
                        break;
                    }
                }
                int scale_r = (P - (lv0 * INV_P[rv0]) % P) % P;
                int cnt = lcnt;
                wc[cnt] = c1; wv[cnt] = scale_r; cnt++;
                if (c2 != (int)SINGLETON_C2) {
                    wc[cnt] = c2; wv[cnt] = (a2 * scale_r) % P; cnt++;
                }
                record_word_working(wc, wv, cnt, max_w);
            }
        }
        idx = (idx + 1) & ORB_HT_MASK;
    }
}

typedef struct {
    int tid, nthreads, max_w;
} ThrArg;

static void *worker_orb_w5(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    int max_w = a->max_w;
    int lhs_max = (max_w >= 5) ? 3 : ((max_w >= 3) ? 2 : 1);
    uint64_t s1[16], s2[16];
    int work_idx = 0;
    for (int oi = 0; oi < NUM_ORBITS && !stop_requested(); oi++) {
        int x0 = ORB_START[oi];
        const uint64_t *v0 = COL_SWAR + ((size_t)x0 * (size_t)P + 1U) * (size_t)NW;
        if (oi % a->nthreads == a->tid) {
            int lc1[1] = {x0}, lv1[1] = {1};
            probe_orb_ht_w5(v0, lc1, lv1, 1, max_w);
        }
        if (lhs_max < 2) continue;
        for (int c1 = x0 + 1; c1 < N_COLS && !stop_requested(); c1++) {
            if ((work_idx++) % a->nthreads != a->tid) continue;
            for (int a1 = 1; a1 < P; a1++) {
                vec_add(s1, v0, COL_SWAR + ((size_t)c1 * (size_t)P + (size_t)a1) * (size_t)NW);
                int lc2[2] = {x0, c1}, lv2[2] = {1, a1};
                probe_orb_ht_w5(s1, lc2, lv2, 2, max_w);
                if (lhs_max >= 3) {
                    for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            vec_add(s2, s1, COL_SWAR + ((size_t)c2 * (size_t)P + (size_t)a2) * (size_t)NW);
                            int lc3[3] = {x0, c1, c2}, lv3[3] = {1, a1, a2};
                            probe_orb_ht_w5(s2, lc3, lv3, 3, max_w);
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_orb_w5(int max_w, int nthreads) {
    size_t n_pairs = (size_t)N_COLS * (size_t)(N_COLS - 1) / 2U * (size_t)(P - 1);
    orb_ht_init((size_t)N_COLS + n_pairs + 16U);
    uint64_t vn[16], vs[16], h;
    for (int c1 = 0; c1 < N_COLS; c1++) {
        const uint64_t *v1 = COL_SWAR + ((size_t)c1 * (size_t)P + 1U) * (size_t)NW;
        if (vec_canon_first(v1, vn, &h)) {
            orb_ht_insert(h, (uint16_t)c1, SINGLETON_C2, 0U);
        } else {
            int wc[1] = {c1}, wv[1] = {1};
            record_word_working(wc, wv, 1, max_w);
        }
        if (max_w >= 4) {
            for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                for (int a2 = 1; a2 < P; a2++) {
                    vec_add(vs, v1, COL_SWAR + ((size_t)c2 * (size_t)P + (size_t)a2) * (size_t)NW);
                    if (vec_canon_first(vs, vn, &h)) {
                        orb_ht_insert(h, (uint16_t)c1, (uint16_t)c2, (uint8_t)a2);
                    } else {
                        int wc[2] = {c1, c2}, wv[2] = {1, a2};
                        record_word_working(wc, wv, 2, max_w);
                    }
                }
            }
        }
    }
    pthread_t th[16];
    ThrArg args[16];
    for (int t = 0; t < nthreads; t++) args[t] = (ThrArg){t, nthreads, max_w};
    spawn_threads(th, nthreads, worker_orb_w5, args, sizeof(ThrArg));
    free(ORB_HT);
    ORB_HT = NULL;
}

/* ------------------------------------------------------------------------- */
/* Orbit-reduced w = 6 (3 + 3 zero-self-match Bloom-hash MITM, all p <= 19)  */
/* ------------------------------------------------------------------------- */

static void run_case2_leaders4_w6(int max_w) {
    if (NUM_ORBITS < 4) return;
    size_t n_pairs = (size_t)N_COLS * (size_t)(N_COLS - 1) / 2U * (size_t)(P - 1);
    orb_ht_init(n_pairs + 16U);
    uint64_t vn[16], vs[16], h;
    for (int c1 = 0; c1 < N_COLS; c1++) {
        const uint64_t *v1 = COL_SWAR + ((size_t)c1 * (size_t)P + 1U) * (size_t)NW;
        for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
            for (int a2 = 1; a2 < P; a2++) {
                vec_add(vs, v1, COL_SWAR + ((size_t)c2 * (size_t)P + (size_t)a2) * (size_t)NW);
                if (vec_canon_first(vs, vn, &h)) {
                    orb_ht_insert(h, (uint16_t)c1, (uint16_t)c2, (uint8_t)a2);
                }
            }
        }
    }
    uint64_t s1[16], s2[16], s3[16];
    for (int o0 = 0; o0 < NUM_ORBITS && !stop_requested(); o0++) {
        int x0 = ORB_START[o0];
        const uint64_t *v0 = COL_SWAR + ((size_t)x0 * (size_t)P + 1U) * (size_t)NW;
        for (int o1 = o0 + 1; o1 < NUM_ORBITS && !stop_requested(); o1++) {
            int x1 = ORB_START[o1];
            for (int a1 = 1; a1 < P; a1++) {
                vec_add(s1, v0, COL_SWAR + ((size_t)x1 * (size_t)P + (size_t)a1) * (size_t)NW);
                for (int o2 = o1 + 1; o2 < NUM_ORBITS && !stop_requested(); o2++) {
                    int x2 = ORB_START[o2];
                    for (int a2 = 1; a2 < P; a2++) {
                        vec_add(s2, s1, COL_SWAR + ((size_t)x2 * (size_t)P + (size_t)a2) * (size_t)NW);
                        for (int o3 = o2 + 1; o3 < NUM_ORBITS; o3++) {
                            int x3 = ORB_START[o3];
                            for (int a3 = 1; a3 < P; a3++) {
                                vec_add(s3, s2, COL_SWAR + ((size_t)x3 * (size_t)P + (size_t)a3) * (size_t)NW);
                                int lc[4] = {x0, x1, x2, x3}, lv[4] = {1, a1, a2, a3};
                                probe_orb_ht_w5(s3, lc, lv, 4, max_w);
                            }
                        }
                    }
                }
            }
        }
    }
    free(ORB_HT);
    ORB_HT = NULL;
}

static uint64_t *W6_BLOOM = NULL;
static uint64_t W6_BMASK = 0;
static size_t W6_BBYTES = 0;

static inline void w6_bset(uint64_t idx) {
    __atomic_fetch_or(&W6_BLOOM[idx >> 6], 1ULL << (idx & 63U), __ATOMIC_RELAXED);
}
static inline int w6_btest(uint64_t idx) {
    return (int)((W6_BLOOM[idx >> 6] >> (idx & 63U)) & 1ULL);
}

static inline void w6_hash6_u128(uint64_t r0, uint64_t r1,
                                 uint64_t *h1, uint64_t *h2, uint64_t *h3,
                                 uint64_t *h4, uint64_t *h5, uint64_t *h6) {
    uint64_t a = mix64(r0 ^ (r1 * 0x9e3779b97f4a7c15ULL));
    uint64_t b = mix64(r1 ^ (r0 * 0xbf58476d1ce4e5b9ULL));
    *h1 = a;
    *h2 = b;
    *h3 = a + b * 0x9e3779b97f4a7c15ULL;
    *h4 = b + a * 0xbf58476d1ce4e5b9ULL;
    *h5 = a + b * 0x94d049bb133111ebULL;
    *h6 = b + a * 0x517cc1b727220a95ULL;
}

static inline void w6_hash6_gen(const uint64_t *vn,
                                uint64_t *h1, uint64_t *h2, uint64_t *h3,
                                uint64_t *h4, uint64_t *h5, uint64_t *h6) {
    uint64_t a = 0x9e3779b97f4a7c15ULL;
    uint64_t b = 0xbf58476d1ce4e5b9ULL;
    for (int w = 0; w < NW; w++) {
        a = mix64(a ^ (vn[w] + (uint64_t)w * 0x517cc1b727220a95ULL));
        b = mix64(b ^ ((vn[w] * 0x94d049bb133111ebULL) + (uint64_t)w * 0x9e3779b97f4a7c15ULL));
    }
    *h1 = a;
    *h2 = b;
    *h3 = a + b * 0x9e3779b97f4a7c15ULL;
    *h4 = b + a * 0xbf58476d1ce4e5b9ULL;
    *h5 = a + b * 0x94d049bb133111ebULL;
    *h6 = b + a * 0x517cc1b727220a95ULL;
}

typedef struct {
    uint64_t r0, r1;
    int i, j, k;
    uint8_t aj, ak;
} W6Cand;

static W6Cand *W6_CANDS = NULL;
static size_t W6_CANDS_N = 0, W6_CANDS_CAP = 0;
static _Atomic int W6_OVERFLOW = 0;
static pthread_mutex_t W6_LOCK = PTHREAD_MUTEX_INITIALIZER;

typedef struct {
    uint64_t k0, k1;
    uint32_t idx;
    uint8_t used;
} W6Slot;

static W6Slot *W6_HT = NULL;
static size_t W6_HT_MASK = 0;

static int W6_ORB_LO = 0, W6_ORB_HI = 0;
static int W6_NEXT_I = 0;
static int W6_USE_NIB = 0;
static int W6_MAX_W = 6;
static int W6_SKIP_LEADER_I = 1;

static void *worker_w6_fill(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    int work = 0;
    if (W6_USE_NIB) {
        for (int oi = W6_ORB_LO; oi < W6_ORB_HI && !stop_requested(); oi++) {
            int x0 = ORB_START[oi];
            uint64_t x00 = NIB_C0[x0][1], x01 = NIB_C1[x0][1];
            for (int c1 = x0 + 1; c1 < N_COLS && !stop_requested(); c1++) {
                if ((work++) % a->nthreads != a->tid) continue;
                for (int a1 = 1; a1 < P; a1++) {
                    uint64_t t0 = nib_add(x00, NIB_C0[c1][a1]);
                    uint64_t t1 = nib_add(x01, NIB_C1[c1][a1]);
                    for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            uint64_t r0 = nib_add(t0, NIB_C0[c2][a2]);
                            uint64_t r1 = nib_add(t1, NIB_C1[c2][a2]);
                            if (nib_canon_first(&r0, &r1)) {
                                uint64_t h1, h2, h3, h4, h5, h6;
                                w6_hash6_u128(r0, r1, &h1, &h2, &h3, &h4, &h5, &h6);
                                w6_bset(h1 & W6_BMASK); w6_bset(h2 & W6_BMASK);
                                w6_bset(h3 & W6_BMASK); w6_bset(h4 & W6_BMASK);
                                w6_bset(h5 & W6_BMASK); w6_bset(h6 & W6_BMASK);
                            }
                        }
                    }
                }
            }
        }
    } else {
        uint64_t s1[16], s2[16], vn[16], dummy_h;
        for (int oi = W6_ORB_LO; oi < W6_ORB_HI && !stop_requested(); oi++) {
            int x0 = ORB_START[oi];
            const uint64_t *v0 = COL_SWAR + ((size_t)x0 * (size_t)P + 1U) * (size_t)NW;
            for (int c1 = x0 + 1; c1 < N_COLS && !stop_requested(); c1++) {
                if ((work++) % a->nthreads != a->tid) continue;
                for (int a1 = 1; a1 < P; a1++) {
                    vec_add(s1, v0, COL_SWAR + ((size_t)c1 * (size_t)P + (size_t)a1) * (size_t)NW);
                    for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            vec_add(s2, s1, COL_SWAR + ((size_t)c2 * (size_t)P + (size_t)a2) * (size_t)NW);
                            if (vec_canon_first(s2, vn, &dummy_h)) {
                                uint64_t h1, h2, h3, h4, h5, h6;
                                w6_hash6_gen(vn, &h1, &h2, &h3, &h4, &h5, &h6);
                                w6_bset(h1 & W6_BMASK); w6_bset(h2 & W6_BMASK);
                                w6_bset(h3 & W6_BMASK); w6_bset(h4 & W6_BMASK);
                                w6_bset(h5 & W6_BMASK); w6_bset(h6 & W6_BMASK);
                            }
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

typedef struct {
    uint64_t r0, r1, h1;
    int i, j, k;
    uint8_t aj, ak;
} W6Pipe;

#define W6_PIPE_N 64
#define W6_PIPE_MASK (W6_PIPE_N - 1)

static inline void w6_pipe_finish(const W6Pipe *it) {
    if (!w6_btest(it->h1 & W6_BMASK)) return;
    uint64_t h2 = W6_USE_NIB
                      ? mix64(it->r1 ^ (it->r0 * 0xbf58476d1ce4e5b9ULL))
                      : it->r1;
    if (!w6_btest(h2 & W6_BMASK)) return;
    uint64_t h3 = it->h1 + h2 * 0x9e3779b97f4a7c15ULL;
    if (!w6_btest(h3 & W6_BMASK)) return;
    uint64_t h4 = h2 + it->h1 * 0xbf58476d1ce4e5b9ULL;
    if (!w6_btest(h4 & W6_BMASK)) return;
    uint64_t h5 = it->h1 + h2 * 0x94d049bb133111ebULL;
    if (!w6_btest(h5 & W6_BMASK)) return;
    uint64_t h6 = h2 + it->h1 * 0x517cc1b727220a95ULL;
    if (!w6_btest(h6 & W6_BMASK)) return;

    pthread_mutex_lock(&W6_LOCK);
    if (W6_CANDS_N < W6_CANDS_CAP) {
        W6_CANDS[W6_CANDS_N++] = (W6Cand){it->r0, it->r1, it->i, it->j, it->k, it->aj, it->ak};
    } else {
        atomic_store_explicit(&W6_OVERFLOW, 1, memory_order_relaxed);
    }
    pthread_mutex_unlock(&W6_LOCK);
}

static void *worker_w6_probe(void *varg) {
    (void)varg;
    W6Pipe pipe[W6_PIPE_N];
    uint32_t head = 0, count = 0;
    uint64_t s1[16], s2[16], vn[16], dummy_h;

    for (;;) {
        if (stop_requested()) break;
        int i = __atomic_fetch_add(&W6_NEXT_I, 1, __ATOMIC_RELAXED);
        if (i >= N_COLS - 2) break;
        if (W6_SKIP_LEADER_I && IS_LEADER[i]) continue;
        if (W6_USE_NIB) {
            uint64_t i0 = NIB_C0[i][1], i1 = NIB_C1[i][1];
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    uint64_t t0 = nib_add(i0, NIB_C0[j][aj]);
                    uint64_t t1 = nib_add(i1, NIB_C1[j][aj]);
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            uint64_t r0 = nib_add(t0, NIB_C0[k][ak]);
                            uint64_t r1 = nib_add(t1, NIB_C1[k][ak]);
                            if (!nib_canon_first(&r0, &r1)) continue;
                            uint64_t h1 = mix64(r0 ^ (r1 * 0x9e3779b97f4a7c15ULL));
                            __builtin_prefetch(&W6_BLOOM[(h1 & W6_BMASK) >> 6], 0, 1);
                            if (count == W6_PIPE_N) {
                                w6_pipe_finish(&pipe[head]);
                            } else {
                                count++;
                            }
                            pipe[head] = (W6Pipe){r0, r1, h1, i, j, k, (uint8_t)aj, (uint8_t)ak};
                            head = (head + 1U) & W6_PIPE_MASK;
                        }
                    }
                }
            }
        } else {
            const uint64_t *vi = COL_SWAR + ((size_t)i * (size_t)P + 1U) * (size_t)NW;
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    vec_add(s1, vi, COL_SWAR + ((size_t)j * (size_t)P + (size_t)aj) * (size_t)NW);
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            vec_add(s2, s1, COL_SWAR + ((size_t)k * (size_t)P + (size_t)ak) * (size_t)NW);
                            if (!vec_canon_first(s2, vn, &dummy_h)) continue;
                            uint64_t h1, h2, h3, h4, h5, h6;
                            w6_hash6_gen(vn, &h1, &h2, &h3, &h4, &h5, &h6);
                            (void)h3; (void)h4; (void)h5; (void)h6;
                            __builtin_prefetch(&W6_BLOOM[(h1 & W6_BMASK) >> 6], 0, 1);
                            if (count == W6_PIPE_N) {
                                w6_pipe_finish(&pipe[head]);
                            } else {
                                count++;
                            }
                            pipe[head] = (W6Pipe){h1, h2, h1, i, j, k, (uint8_t)aj, (uint8_t)ak};
                            head = (head + 1U) & W6_PIPE_MASK;
                        }
                    }
                }
            }
        }
    }
    uint32_t rem = count;
    uint32_t pos = (head + W6_PIPE_N - count) & W6_PIPE_MASK;
    while (rem--) {
        w6_pipe_finish(&pipe[pos]);
        pos = (pos + 1U) & W6_PIPE_MASK;
    }
    return NULL;
}

static void w6_check_lhs_match(uint64_t k0, uint64_t k1,
                               const int *lcols, const int *lcoefs, int lcnt) {
    size_t idx = (size_t)mix64(k0 ^ (k1 * 0x9e3779b97f4a7c15ULL)) & W6_HT_MASK;
    while (W6_HT[idx].used) {
        if (W6_HT[idx].k0 == k0 && W6_HT[idx].k1 == k1) {
            const W6Cand *c = &W6_CANDS[W6_HT[idx].idx];
            int wc[8], wv[8];
            for (int t = 0; t < lcnt; t++) {
                wc[t] = lcols[t];
                wv[t] = lcoefs[t];
            }
            wc[lcnt] = c->i; wc[lcnt + 1] = c->j; wc[lcnt + 2] = c->k;
            for (int lam = 1; lam < P; lam++) {
                wv[lcnt] = lam;
                wv[lcnt + 1] = (c->aj * lam) % P;
                wv[lcnt + 2] = (c->ak * lam) % P;
                if (record_word_working(wc, wv, lcnt + 3, W6_MAX_W)) break;
            }
        }
        idx = (idx + 1U) & W6_HT_MASK;
    }
}

static void *worker_w6_verify(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    int work = 0;
    if (W6_USE_NIB) {
        for (int oi = W6_ORB_LO; oi < W6_ORB_HI && !stop_requested(); oi++) {
            int x0 = ORB_START[oi];
            uint64_t x00 = NIB_C0[x0][1], x01 = NIB_C1[x0][1];
            for (int c1 = x0 + 1; c1 < N_COLS && !stop_requested(); c1++) {
                if ((work++) % a->nthreads != a->tid) continue;
                for (int a1 = 1; a1 < P; a1++) {
                    uint64_t t0 = nib_add(x00, NIB_C0[c1][a1]);
                    uint64_t t1 = nib_add(x01, NIB_C1[c1][a1]);
                    for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            uint64_t r0 = nib_add(t0, NIB_C0[c2][a2]);
                            uint64_t r1 = nib_add(t1, NIB_C1[c2][a2]);
                            if (nib_canon_first(&r0, &r1)) {
                                int lc[3] = {x0, c1, c2}, lv[3] = {1, a1, a2};
                                w6_check_lhs_match(r0, r1, lc, lv, 3);
                            }
                        }
                    }
                }
            }
        }
    } else {
        uint64_t s1[16], s2[16], vn[16], dummy_h;
        for (int oi = W6_ORB_LO; oi < W6_ORB_HI && !stop_requested(); oi++) {
            int x0 = ORB_START[oi];
            const uint64_t *v0 = COL_SWAR + ((size_t)x0 * (size_t)P + 1U) * (size_t)NW;
            for (int c1 = x0 + 1; c1 < N_COLS && !stop_requested(); c1++) {
                if ((work++) % a->nthreads != a->tid) continue;
                for (int a1 = 1; a1 < P; a1++) {
                    vec_add(s1, v0, COL_SWAR + ((size_t)c1 * (size_t)P + (size_t)a1) * (size_t)NW);
                    for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            vec_add(s2, s1, COL_SWAR + ((size_t)c2 * (size_t)P + (size_t)a2) * (size_t)NW);
                            if (vec_canon_first(s2, vn, &dummy_h)) {
                                uint64_t h1, h2, h3, h4, h5, h6;
                                w6_hash6_gen(vn, &h1, &h2, &h3, &h4, &h5, &h6);
                                (void)h3; (void)h4; (void)h5; (void)h6;
                                int lc[3] = {x0, c1, c2}, lv[3] = {1, a1, a2};
                                w6_check_lhs_match(h1, h2, lc, lv, 3);
                            }
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_orb_bloom_w6(int nthreads) {
    run_orb_w5(5, nthreads);
    if (stop_requested()) return;
    run_case2_leaders4_w6(6);
    if (stop_requested()) return;

    W6_USE_NIB = ((P == 5 || P == 7) && RHO <= 32) ? 1 : 0;
    W6_MAX_W = 6;
    W6_SKIP_LEADER_I = 1;

    uint64_t total_lhs = 0;
    for (int oi = 0; oi < NUM_ORBITS; oi++) {
        uint64_t rem = (uint64_t)(N_COLS - ORB_START[oi] - 1);
        total_lhs += (rem * (rem > 0 ? rem - 1 : 0) / 2ULL) * (uint64_t)((P - 1) * (P - 1));
    }
    uint64_t batch_cap = 450000000ULL;
    uint64_t bbits_log2 = 24;
    uint64_t target_items = (total_lhs < batch_cap) ? total_lhs : batch_cap;
    while ((1ULL << bbits_log2) < target_items * 24ULL && bbits_log2 < 34) bbits_log2++;
    uint64_t bbits = 1ULL << bbits_log2;
    W6_BMASK = bbits - 1ULL;
    W6_BBYTES = (size_t)(bbits >> 3);

    W6_BLOOM = (uint64_t *)mmap(NULL, W6_BBYTES, PROT_READ | PROT_WRITE,
                                MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (W6_BLOOM == MAP_FAILED) fail_msg(2, "mmap W6_BLOOM failed");
#ifdef MADV_HUGEPAGE
    madvise(W6_BLOOM, W6_BBYTES, MADV_HUGEPAGE);
#endif
    W6_CANDS_CAP = 30000000U;
    W6_CANDS = (W6Cand *)malloc(W6_CANDS_CAP * sizeof(W6Cand));
    if (!W6_CANDS) fail_msg(2, "OOM W6_CANDS");

    int oi = 0;
    while (oi < NUM_ORBITS && !stop_requested()) {
        int lo = oi;
        uint64_t acc = 0;
        while (oi < NUM_ORBITS) {
            uint64_t rem = (uint64_t)(N_COLS - ORB_START[oi] - 1);
            uint64_t add = (rem * (rem > 0 ? rem - 1 : 0) / 2ULL) * (uint64_t)((P - 1) * (P - 1));
            if (oi > lo && acc + add > batch_cap) break;
            acc += add;
            oi++;
        }
        W6_ORB_LO = lo;
        W6_ORB_HI = oi;
        memset(W6_BLOOM, 0, W6_BBYTES);
        W6_CANDS_N = 0;
        atomic_store_explicit(&W6_OVERFLOW, 0, memory_order_relaxed);
        W6_NEXT_I = 0;

        pthread_t th[16];
        ThrArg args[16];
        for (int t = 0; t < nthreads; t++) args[t] = (ThrArg){t, nthreads, 6};
        spawn_threads(th, nthreads, worker_w6_fill, args, sizeof(ThrArg));
        spawn_threads(th, nthreads, worker_w6_probe, args, sizeof(ThrArg));
        if (atomic_load_explicit(&W6_OVERFLOW, memory_order_relaxed)) {
            fail_msg(2, "W6_CANDS overflow (increase Bloom size or reduce batch_cap)");
        }

        if (W6_CANDS_N > 0 && !stop_requested()) {
            size_t hcap = 1024;
            while (hcap < W6_CANDS_N * 2) hcap <<= 1;
            W6_HT = (W6Slot *)calloc(hcap, sizeof(W6Slot));
            if (!W6_HT) fail_msg(2, "OOM W6_HT");
            W6_HT_MASK = hcap - 1;
            for (size_t i = 0; i < W6_CANDS_N; i++) {
                size_t idx = (size_t)mix64(W6_CANDS[i].r0 ^ (W6_CANDS[i].r1 * 0x9e3779b97f4a7c15ULL)) & W6_HT_MASK;
                while (W6_HT[idx].used) idx = (idx + 1U) & W6_HT_MASK;
                W6_HT[idx].k0 = W6_CANDS[i].r0;
                W6_HT[idx].k1 = W6_CANDS[i].r1;
                W6_HT[idx].idx = (uint32_t)i;
                W6_HT[idx].used = 1;
            }
            spawn_threads(th, nthreads, worker_w6_verify, args, sizeof(ThrArg));
            free(W6_HT);
            W6_HT = NULL;
        }
    }
    free(W6_CANDS); W6_CANDS = NULL;
    munmap(W6_BLOOM, W6_BBYTES); W6_BLOOM = NULL;
}

/* ------------------------------------------------------------------------- */
/* Orbit-reduced w = 7 (3 + 4 batched Bloom-hash MITM, all primes p <= 19)   */
/* ------------------------------------------------------------------------- */

static int W7_NEXT_I = 0;
static int W7_I_LO = 0, W7_I_HI = 0;

static void *worker_w7_fill_b3(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    if (W6_USE_NIB) {
        for (int i = W7_I_LO + a->tid; i < W7_I_HI && !stop_requested(); i += a->nthreads) {
            uint64_t i0 = NIB_C0[i][1], i1 = NIB_C1[i][1];
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    uint64_t t0 = nib_add(i0, NIB_C0[j][aj]);
                    uint64_t t1 = nib_add(i1, NIB_C1[j][aj]);
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            uint64_t r0 = nib_add(t0, NIB_C0[k][ak]);
                            uint64_t r1 = nib_add(t1, NIB_C1[k][ak]);
                            if (nib_canon_first(&r0, &r1)) {
                                uint64_t h1, h2, h3, h4, h5, h6;
                                w6_hash6_u128(r0, r1, &h1, &h2, &h3, &h4, &h5, &h6);
                                w6_bset(h1 & W6_BMASK); w6_bset(h2 & W6_BMASK);
                                w6_bset(h3 & W6_BMASK); w6_bset(h4 & W6_BMASK);
                                w6_bset(h5 & W6_BMASK); w6_bset(h6 & W6_BMASK);
                            }
                        }
                    }
                }
            }
        }
    } else {
        uint64_t s1[16], s2[16], vn[16], dummy_h;
        for (int i = W7_I_LO + a->tid; i < W7_I_HI && !stop_requested(); i += a->nthreads) {
            const uint64_t *vi = COL_SWAR + ((size_t)i * (size_t)P + 1U) * (size_t)NW;
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    vec_add(s1, vi, COL_SWAR + ((size_t)j * (size_t)P + (size_t)aj) * (size_t)NW);
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            vec_add(s2, s1, COL_SWAR + ((size_t)k * (size_t)P + (size_t)ak) * (size_t)NW);
                            if (vec_canon_first(s2, vn, &dummy_h)) {
                                uint64_t h1, h2, h3, h4, h5, h6;
                                w6_hash6_gen(vn, &h1, &h2, &h3, &h4, &h5, &h6);
                                w6_bset(h1 & W6_BMASK); w6_bset(h2 & W6_BMASK);
                                w6_bset(h3 & W6_BMASK); w6_bset(h4 & W6_BMASK);
                                w6_bset(h5 & W6_BMASK); w6_bset(h6 & W6_BMASK);
                            }
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

typedef struct {
    uint64_t r0, r1;
    int x0, c1, c2, c3;
    uint8_t a1, a2, a3;
} W7Cand;

static W7Cand *W7_CANDS = NULL;
static size_t W7_CANDS_N = 0, W7_CANDS_CAP = 0;

typedef struct {
    uint64_t r0, r1, h1;
    int x0, c1, c2, c3;
    uint8_t a1, a2, a3;
} W7Pipe;

static inline void w7_pipe_finish(const W7Pipe *it) {
    if (!w6_btest(it->h1 & W6_BMASK)) return;
    uint64_t h2 = W6_USE_NIB
                      ? mix64(it->r1 ^ (it->r0 * 0xbf58476d1ce4e5b9ULL))
                      : it->r1;
    if (!w6_btest(h2 & W6_BMASK)) return;
    uint64_t h3 = it->h1 + h2 * 0x9e3779b97f4a7c15ULL;
    if (!w6_btest(h3 & W6_BMASK)) return;
    uint64_t h4 = h2 + it->h1 * 0xbf58476d1ce4e5b9ULL;
    if (!w6_btest(h4 & W6_BMASK)) return;
    uint64_t h5 = it->h1 + h2 * 0x94d049bb133111ebULL;
    if (!w6_btest(h5 & W6_BMASK)) return;
    uint64_t h6 = h2 + it->h1 * 0x517cc1b727220a95ULL;
    if (!w6_btest(h6 & W6_BMASK)) return;

    pthread_mutex_lock(&W6_LOCK);
    if (W7_CANDS_N < W7_CANDS_CAP) {
        W7_CANDS[W7_CANDS_N++] = (W7Cand){it->r0, it->r1, it->x0, it->c1, it->c2, it->c3, it->a1, it->a2, it->a3};
    } else {
        atomic_store_explicit(&W6_OVERFLOW, 1, memory_order_relaxed);
    }
    pthread_mutex_unlock(&W6_LOCK);
}

static void *worker_w7_probe_lhs4(void *varg) {
    (void)varg;
    W7Pipe pipe[W6_PIPE_N];
    uint32_t head = 0, count = 0;
    uint64_t s1[16], s2[16], s3[16], vn[16], dummy_h;

    for (;;) {
        if (stop_requested()) break;
        int oi = __atomic_fetch_add(&W7_NEXT_I, 1, __ATOMIC_RELAXED);
        if (oi >= NUM_ORBITS) break;
        int x0 = ORB_START[oi];
        if (W6_USE_NIB) {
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
                                    uint64_t r0 = nib_add(s20, NIB_C0[c3][a3]);
                                    uint64_t r1 = nib_add(s21, NIB_C1[c3][a3]);
                                    if (!nib_canon_first(&r0, &r1)) continue;
                                    uint64_t h1 = mix64(r0 ^ (r1 * 0x9e3779b97f4a7c15ULL));
                                    __builtin_prefetch(&W6_BLOOM[(h1 & W6_BMASK) >> 6], 0, 1);
                                    if (count == W6_PIPE_N) {
                                        w7_pipe_finish(&pipe[head]);
                                    } else {
                                        count++;
                                    }
                                    pipe[head] = (W7Pipe){r0, r1, h1, x0, c1, c2, c3, (uint8_t)a1, (uint8_t)a2, (uint8_t)a3};
                                    head = (head + 1U) & W6_PIPE_MASK;
                                }
                            }
                        }
                    }
                }
            }
        } else {
            const uint64_t *v0 = COL_SWAR + ((size_t)x0 * (size_t)P + 1U) * (size_t)NW;
            for (int c1 = x0 + 1; c1 < N_COLS - 2 && !stop_requested(); c1++) {
                for (int a1 = 1; a1 < P; a1++) {
                    vec_add(s1, v0, COL_SWAR + ((size_t)c1 * (size_t)P + (size_t)a1) * (size_t)NW);
                    for (int c2 = c1 + 1; c2 < N_COLS - 1; c2++) {
                        for (int a2 = 1; a2 < P; a2++) {
                            vec_add(s2, s1, COL_SWAR + ((size_t)c2 * (size_t)P + (size_t)a2) * (size_t)NW);
                            for (int c3 = c2 + 1; c3 < N_COLS; c3++) {
                                for (int a3 = 1; a3 < P; a3++) {
                                    vec_add(s3, s2, COL_SWAR + ((size_t)c3 * (size_t)P + (size_t)a3) * (size_t)NW);
                                    if (!vec_canon_first(s3, vn, &dummy_h)) continue;
                                    uint64_t h1, h2, h3, h4, h5, h6;
                                    w6_hash6_gen(vn, &h1, &h2, &h3, &h4, &h5, &h6);
                                    (void)h3; (void)h4; (void)h5; (void)h6;
                                    __builtin_prefetch(&W6_BLOOM[(h1 & W6_BMASK) >> 6], 0, 1);
                                    if (count == W6_PIPE_N) {
                                        w7_pipe_finish(&pipe[head]);
                                    } else {
                                        count++;
                                    }
                                    pipe[head] = (W7Pipe){h1, h2, h1, x0, c1, c2, c3, (uint8_t)a1, (uint8_t)a2, (uint8_t)a3};
                                    head = (head + 1U) & W6_PIPE_MASK;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    uint32_t rem = count;
    uint32_t pos = (head + W6_PIPE_N - count) & W6_PIPE_MASK;
    while (rem--) {
        w7_pipe_finish(&pipe[pos]);
        pos = (pos + 1U) & W6_PIPE_MASK;
    }
    return NULL;
}

static inline void w7_verify_hit(uint64_t k0, uint64_t k1, int i, int j, int k, int aj, int ak) {
    size_t idx = (size_t)mix64(k0 ^ (k1 * 0x9e3779b97f4a7c15ULL)) & W6_HT_MASK;
    while (W6_HT[idx].used) {
        if (W6_HT[idx].k0 == k0 && W6_HT[idx].k1 == k1) {
            const W7Cand *c = &W7_CANDS[W6_HT[idx].idx];
            int wc[7] = {c->x0, c->c1, c->c2, c->c3, i, j, k};
            int wv[7];
            wv[0] = 1; wv[1] = c->a1; wv[2] = c->a2; wv[3] = c->a3;
            for (int lam = 1; lam < P; lam++) {
                wv[4] = lam;
                wv[5] = (aj * lam) % P;
                wv[6] = (ak * lam) % P;
                if (record_word_working(wc, wv, 7, 7)) break;
            }
        }
        idx = (idx + 1U) & W6_HT_MASK;
    }
}

static void *worker_w7_verify_b3(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    if (W6_USE_NIB) {
        for (int i = W7_I_LO + a->tid; i < W7_I_HI && !stop_requested(); i += a->nthreads) {
            uint64_t i0 = NIB_C0[i][1], i1 = NIB_C1[i][1];
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    uint64_t t0 = nib_add(i0, NIB_C0[j][aj]);
                    uint64_t t1 = nib_add(i1, NIB_C1[j][aj]);
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            uint64_t r0 = nib_add(t0, NIB_C0[k][ak]);
                            uint64_t r1 = nib_add(t1, NIB_C1[k][ak]);
                            if (!nib_canon_first(&r0, &r1)) continue;
                            w7_verify_hit(r0, r1, i, j, k, aj, ak);
                        }
                    }
                }
            }
        }
    } else {
        uint64_t s1[16], s2[16], vn[16], dummy_h;
        for (int i = W7_I_LO + a->tid; i < W7_I_HI && !stop_requested(); i += a->nthreads) {
            const uint64_t *vi = COL_SWAR + ((size_t)i * (size_t)P + 1U) * (size_t)NW;
            for (int j = i + 1; j < N_COLS - 1 && !stop_requested(); j++) {
                for (int aj = 1; aj < P; aj++) {
                    vec_add(s1, vi, COL_SWAR + ((size_t)j * (size_t)P + (size_t)aj) * (size_t)NW);
                    for (int k = j + 1; k < N_COLS; k++) {
                        for (int ak = 1; ak < P; ak++) {
                            vec_add(s2, s1, COL_SWAR + ((size_t)k * (size_t)P + (size_t)ak) * (size_t)NW);
                            if (!vec_canon_first(s2, vn, &dummy_h)) continue;
                            uint64_t h1, h2, h3, h4, h5, h6;
                            w6_hash6_gen(vn, &h1, &h2, &h3, &h4, &h5, &h6);
                            (void)h3; (void)h4; (void)h5; (void)h6;
                            w7_verify_hit(h1, h2, i, j, k, aj, ak);
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_orb_bloom_w7(int nthreads) {
    run_orb_bloom_w6(nthreads);
    if (stop_requested()) return;
    W6_USE_NIB = ((P == 5 || P == 7) && RHO <= 32) ? 1 : 0;

    uint64_t batch_cap = 450000000ULL;
    uint64_t n_b3 = 0;
    if (N_COLS >= 3) {
        uint64_t a = (uint64_t)N_COLS;
        uint64_t b = (uint64_t)(N_COLS - 1);
        uint64_t c = (uint64_t)(N_COLS - 2);
        if ((a % 2U) == 0U) a /= 2U; else b /= 2U;
        if ((a % 3U) == 0U) a /= 3U; else if ((b % 3U) == 0U) b /= 3U; else c /= 3U;
        uint64_t pm1sq = (uint64_t)(P - 1) * (uint64_t)(P - 1);
        if (a <= UINT64_MAX / b && a * b <= UINT64_MAX / c && (a * b * c) <= UINT64_MAX / pm1sq) {
            n_b3 = a * b * c * pm1sq;
        } else {
            n_b3 = batch_cap;
        }
    }
    uint64_t target_items = (n_b3 < batch_cap) ? n_b3 : batch_cap;
    uint64_t bbits_log2 = 24;
    while ((1ULL << bbits_log2) < target_items * 24ULL && bbits_log2 < 34) bbits_log2++;
    uint64_t bbits = 1ULL << bbits_log2;
    W6_BMASK = bbits - 1ULL;
    W6_BBYTES = (size_t)(bbits >> 3);

    W6_BLOOM = (uint64_t *)mmap(NULL, W6_BBYTES, PROT_READ | PROT_WRITE,
                                MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (W6_BLOOM == MAP_FAILED) fail_msg(2, "mmap W7_BLOOM failed");
#ifdef MADV_HUGEPAGE
    madvise(W6_BLOOM, W6_BBYTES, MADV_HUGEPAGE);
#endif
    W7_CANDS_CAP = 20000000U;
    W7_CANDS = (W7Cand *)malloc(W7_CANDS_CAP * sizeof(W7Cand));
    if (!W7_CANDS) fail_msg(2, "OOM W7_CANDS");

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
        W7_I_LO = lo;
        W7_I_HI = i_cur;
        memset(W6_BLOOM, 0, W6_BBYTES);
        W7_CANDS_N = 0;
        atomic_store_explicit(&W6_OVERFLOW, 0, memory_order_relaxed);
        W7_NEXT_I = 0;

        pthread_t th[16];
        ThrArg args[16];
        for (int t = 0; t < nthreads; t++) args[t] = (ThrArg){t, nthreads, 7};
        spawn_threads(th, nthreads, worker_w7_fill_b3, args, sizeof(ThrArg));
        spawn_threads(th, nthreads, worker_w7_probe_lhs4, args, sizeof(ThrArg));
        if (atomic_load_explicit(&W6_OVERFLOW, memory_order_relaxed)) fail_msg(2, "W7_CANDS overflow");

        if (W7_CANDS_N > 0 && !stop_requested()) {
            size_t hcap = 1024;
            while (hcap < W7_CANDS_N * 2) hcap <<= 1;
            W6_HT = (W6Slot *)calloc(hcap, sizeof(W6Slot));
            if (!W6_HT) fail_msg(2, "OOM W7_HT");
            W6_HT_MASK = hcap - 1;
            for (size_t i = 0; i < W7_CANDS_N; i++) {
                size_t idx = (size_t)mix64(W7_CANDS[i].r0 ^ (W7_CANDS[i].r1 * 0x9e3779b97f4a7c15ULL)) & W6_HT_MASK;
                while (W6_HT[idx].used) idx = (idx + 1U) & W6_HT_MASK;
                W6_HT[idx].k0 = W7_CANDS[i].r0;
                W6_HT[idx].k1 = W7_CANDS[i].r1;
                W6_HT[idx].idx = (uint32_t)i;
                W6_HT[idx].used = 1;
            }
            spawn_threads(th, nthreads, worker_w7_verify_b3, args, sizeof(ThrArg));
            free(W6_HT);
            W6_HT = NULL;
        }
    }
    free(W7_CANDS); W7_CANDS = NULL;
    munmap(W6_BLOOM, W6_BBYTES); W6_BLOOM = NULL;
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
        for (int a = 0; a < P; a++)
            for (int b = 0; b < P; b++) MUL_MOD[a][b] = (uint8_t)((a * b) % P);

        char stag[16];
        if (!reader_next_tok(&tr, stag, sizeof(stag)) || strcmp(stag, "S") != 0) {
            fail_msg(2, "missing S line");
        }
        uint8_t *H = build_rm_lex(P, M_DIM, R_DEG, &DIM_H, &N_FULL);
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

        /* Forward Gauss-Jordan elimination on S */
        for (int i = 0; i < K_PUNC; i++) {
            int sc = s_cols[i];
            int piv = -1;
            for (int r = i; r < DIM_H; r++) {
                if (H[(size_t)r * (size_t)N_FULL + (size_t)sc] != 0) {
                    piv = r;
                    break;
                }
            }
            if (piv < 0) fail_msg(2, "rank-deficient puncture set S");
            if (piv != i) {
                for (int j = 0; j < N_FULL; j++) {
                    uint8_t tmp = H[(size_t)i * (size_t)N_FULL + (size_t)j];
                    H[(size_t)i * (size_t)N_FULL + (size_t)j] = H[(size_t)piv * (size_t)N_FULL + (size_t)j];
                    H[(size_t)piv * (size_t)N_FULL + (size_t)j] = tmp;
                }
            }
            int inv = INV_P[H[(size_t)i * (size_t)N_FULL + (size_t)sc]];
            if (inv != 1) {
                uint8_t *rp = H + (size_t)i * (size_t)N_FULL;
                for (int j = 0; j < N_FULL; j++) rp[j] = (uint8_t)((rp[j] * inv) % P);
            }
            const uint8_t *rp = H + (size_t)i * (size_t)N_FULL;
            for (int r = 0; r < DIM_H; r++) {
                if (r == i) continue;
                int f = H[(size_t)r * (size_t)N_FULL + (size_t)sc];
                if (!f) continue;
                int mf = P - f;
                uint8_t *rr = H + (size_t)r * (size_t)N_FULL;
                for (int j = 0; j < N_FULL; j++) rr[j] = (uint8_t)((rr[j] + mf * rp[j]) % P);
            }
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

        g1_orig = (uint8_t *)malloc((size_t)(K_PUNC ? K_PUNC : 1) * (size_t)N_COLS);
        g0_orig = (uint8_t *)malloc((size_t)RHO * (size_t)N_COLS);
        if (!g1_orig || !g0_orig) fail_msg(2, "OOM G0/G1");
        for (int r = 0; r < K_PUNC; r++) {
            for (int c = 0; c < N_COLS; c++) {
                g1_orig[(size_t)r * (size_t)N_COLS + (size_t)c] = H[(size_t)r * (size_t)N_FULL + (size_t)keep_orig[c]];
            }
        }
        for (int r = 0; r < RHO; r++) {
            for (int c = 0; c < N_COLS; c++) {
                g0_orig[(size_t)r * (size_t)N_COLS + (size_t)c] = H[(size_t)(K_PUNC + r) * (size_t)N_FULL + (size_t)keep_orig[c]];
            }
        }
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
        for (int a = 0; a < P; a++)
            for (int b = 0; b < P; b++) MUL_MOD[a][b] = (uint8_t)((a * b) % P);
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

    /* Forward RREF on G0 */
    uint8_t *g0_rref = (uint8_t *)malloc((size_t)RHO * (size_t)N_COLS);
    int piv_cols[MAX_RHO];
    if (!g0_rref) fail_msg(2, "OOM g0_rref");
    memcpy(g0_rref, g0_orig, (size_t)RHO * (size_t)N_COLS);
    int rk0 = rref_forward(g0_rref, RHO, N_COLS, P, piv_cols);
    if (IS_RM && rk0 != RHO) fail_msg(2, "G0 is rank-deficient");
    RHO = rk0;

    /* Optional symmetry block G <num_gens> */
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
            verify_rowspace_invariance(g0_orig, g0_rref, piv_cols, RHO, N_COLS, P, pk);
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
        int *bfs = (int *)malloc((size_t)N_COLS * sizeof(int));
        OrbTmp *otmp = (OrbTmp *)malloc((size_t)N_COLS * sizeof(OrbTmp));
        if (!vis || !bfs || !otmp) fail_msg(2, "OOM orbits");
        NUM_ORBITS = 0;
        int covered = 0;
        for (int s = 0; s < N_COLS; s++) {
            if (vis[s]) continue;
            int qh = 0, qt = 0;
            bfs[qt++] = s;
            vis[s] = 1;
            while (qh < qt) {
                int u = bfs[qh++];
                for (int g = 0; g < NUM_GENS; g++) {
                    int v = gen_perms_k[g][u];
                    if (!vis[v]) {
                        vis[v] = 1;
                        bfs[qt++] = v;
                    }
                }
            }
            otmp[NUM_ORBITS].size = qt;
            otmp[NUM_ORBITS].members = (int *)malloc((size_t)qt * sizeof(int));
            if (!otmp[NUM_ORBITS].members) fail_msg(2, "OOM orb members");
            memcpy(otmp[NUM_ORBITS].members, bfs, (size_t)qt * sizeof(int));
            covered += qt;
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
        free(bfs);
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
            G0_RAW[(size_t)r * (size_t)N_COLS + (size_t)c] = g0_rref[(size_t)r * (size_t)N_COLS + (size_t)perm_ord[c]];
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
    free(g0_rref);
    free(g0_orig);
    free(g1_orig);
    free(s_set);
    free(full_to_k);
    free(keep_orig);

    NW = (RHO + 7) / 8;
    REP_128_MINUS_P = 0x0101010101010101ULL * (uint64_t)(128 - P);
    size_t swar_elems = (size_t)N_COLS * (size_t)P * (size_t)(NW ? NW : 1);
    COL_SWAR = (uint64_t *)calloc(swar_elems, sizeof(uint64_t));
    if (!COL_SWAR) fail_msg(2, "OOM COL_SWAR");
    for (int c = 0; c < N_COLS; c++) {
        for (int a = 1; a < P; a++) {
            uint64_t *dst = COL_SWAR + ((size_t)c * (size_t)P + (size_t)a) * (size_t)NW;
            for (int r = 0; r < RHO; r++) {
                uint64_t v = (uint64_t)((G0_RAW[(size_t)r * (size_t)N_COLS + (size_t)c] * a) % P);
                dst[r >> 3] |= v << ((r & 7) * 8);
            }
        }
    }

    if ((P == 5 || P == 7) && RHO <= 32) {
        NIB_ADD_BIAS = 0x1111111111111111ULL * (uint64_t)(8 - P);
        for (int c = 0; c < N_COLS; c++) {
            for (int a = 1; a < P; a++) {
                uint64_t w0 = 0, w1 = 0;
                for (int r = 0; r < RHO; r++) {
                    uint64_t v = (uint64_t)((G0_RAW[(size_t)r * (size_t)N_COLS + (size_t)c] * a) % P);
                    if (r < 16) w0 |= v << (r * 4);
                    else w1 |= v << ((r - 16) * 4);
                }
                NIB_C0[c][a] = w0;
                NIB_C1[c][a] = w1;
            }
        }
    }

    if (NUM_GENS == 0) {
        if (max_w > 6) fail_msg(2, "full no-symmetry mode supports max_w <= 6");
        run_full_no_symmetry(max_w);
    } else if (max_w <= 5) {
        run_orb_w5(max_w, nthreads);
    } else if (max_w == 6) {
        run_orb_bloom_w6(nthreads);
    } else if (max_w == 7) {
        run_orb_bloom_w7(nthreads);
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
    free(COL_SWAR);
    free(G0_RAW);
    free(G1_RAW);
    free(WORDS);
    return 0;
}
