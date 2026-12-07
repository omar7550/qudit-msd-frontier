/* Engine 1 (Hash / Bloom-Hash MITM) for exact certification of punctured Reed-Muller
 * triorthogonal codes over F_p (p in {3, 5, 7}), with optional AGL(m, p) orbit-reduction.
 *
 * Independent implementation details:
 *   - Monomial generation: lexicographic exponent order.
 *   - Shortening: forward Gauss-Jordan elimination on S -> G1 (k x n) and G0 (rho x n),
 *     followed by forward RREF on G0.
 *   - Group invariance check: verifies every generator is a bijection on 0..N-1 (or 0..n-1),
 *     maps S -> S and K -> K, preserves rowspace(G0) directly via RREF reduction of G0 * P_g,
 *     and verifies disjoint orbit partition covering all n coordinates of K.
 *   - Normalization: scales vectors by the inverse of their FIRST nonzero entry.
 *   - Matching: open-addressing exact-key hash tables (byte-SWAR / nibble-SWAR / bit-sliced F_3)
 *     and 4-hash hugepage-backed Bloom pre-filter for high-weight orbit-reduced runs.
 *   - Every reported codeword is reconstructed in original 1-indexed labels and re-verified
 *     digit-by-digit against the raw G0 matrix (and G1 in RM mode).
 *   - Strict fail-closed pthread_create error handling (exit status 3, no RESULT line).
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
#define MAX_W_LIM 8
#define MAX_WORDS_STORE 2000000
_Static_assert(MAX_N <= 8192, "MAX_N exceeds 13-bit OrbSlot column index");

static int IS_RM = 0;
static int P = 0, M_DIM = 0, R_DEG = 0;
static int N_FULL = 0, DIM_H = 0, K_PUNC = 0;
static int RHO = 0, N_COLS = 0;
static int INV_P[8];

/* Original labels (1-indexed) for surviving columns of G0 */
static int ORIG_LABEL[MAX_N];
/* Reordered labels after orbit grouping (in orbit-reduced mode, col c corresponds to ORIG_LABEL[PERM_ORD[c]]) */
static int COL_LABEL[MAX_N];
static int NUM_GENS = 0;
static int NUM_ORBITS = 0;
static int ORB_START[MAX_N];
static int ORB_SIZE[MAX_N];

/* Raw G0 (RHO x N_COLS) in working column order, and G1 (K_PUNC x N_COLS) in working column order */
static uint8_t *G0_RAW = NULL; /* row-major: G0_RAW[r * N_COLS + c] */
static uint8_t *G1_RAW = NULL; /* row-major: G1_RAW[r * N_COLS + c] */

/* Working representations */
static int NW = 0; /* ceil(RHO / 8) */
static uint64_t REP_128_MINUS_P = 0;
static const uint64_t REP_80 = 0x8080808080808080ULL;
static uint64_t *COL_SWAR = NULL; /* [(c * P + a) * NW + w] */

/* Specialized fast representations */
static uint64_t F3_B0_0[MAX_N], F3_B1_0[MAX_N], F3_B0_1[MAX_N], F3_B1_1[MAX_N];
static uint64_t F5_C0[MAX_N][5], F5_C1[MAX_N][5];

static int modinv(int a, int p) {
    a %= p;
    if (a < 0) a += p;
    for (int x = 1; x < p; x++) {
        if ((a * x) % p == 1) return x;
    }
    return 0;
}

static void fail_msg(int code, const char *msg) {
    fprintf(stderr, "engine_hash error: %s\n", msg);
    exit(code);
}

static void spawn_threads(pthread_t *th, int nthreads, void *(*fn)(void *), void *args, size_t arg_stride) {
    for (int t = 0; t < nthreads; t++) {
        int rc = pthread_create(&th[t], NULL, fn, (char *)args + (size_t)t * arg_stride);
        if (rc != 0) {
            fprintf(stderr, "engine_hash fatal: pthread_create failed (rc=%d, errno=%d)\n", rc, errno);
            fflush(stderr);
            _exit(3);
        }
    }
    for (int t = 0; t < nthreads; t++) {
        int rc = pthread_join(th[t], NULL);
        if (rc != 0) {
            fprintf(stderr, "engine_hash fatal: pthread_join failed (rc=%d)\n", rc);
            fflush(stderr);
            _exit(3);
        }
    }
}

/* ------------------------------------------------------------------------- */
/* Reed-Muller construction, forward Gauss-Jordan shortening, triorth check  */
/* ------------------------------------------------------------------------- */

static int count_monomials(int p, int m, int r) {
    int exp_v[16] = {0};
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
    if (m < 1 || m > 12 || r < 0 || r > m * (p - 1)) fail_msg(2, "invalid RM parameters");
    int n = 1;
    for (int i = 0; i < m; i++) {
        if (n > MAX_N / p) fail_msg(2, "N_FULL exceeds MAX_N");
        n *= p;
    }
    int dim = count_monomials(p, m, r);
    uint8_t *H = (uint8_t *)malloc((size_t)dim * (size_t)n);
    if (!H) fail_msg(2, "OOM building RM generator");

    /* Precompute coordinates X[c][i] */
    uint8_t *X = (uint8_t *)malloc((size_t)n * (size_t)m);
    if (!X) fail_msg(2, "OOM building points");
    for (int c = 0; c < n; c++) {
        int tmp = c;
        for (int i = 0; i < m; i++) {
            X[(size_t)c * (size_t)m + (size_t)i] = (uint8_t)(tmp % p);
            tmp /= p;
        }
    }

    int exp_v[16] = {0};
    int row = 0;
    for (;;) {
        int sum = 0;
        for (int i = 0; i < m; i++) sum += exp_v[i];
        if (sum <= r) {
            uint8_t *hr = H + (size_t)row * (size_t)n;
            for (int c = 0; c < n; c++) {
                int val = 1;
                for (int i = 0; i < m; i++) {
                    int x = X[(size_t)c * (size_t)m + (size_t)i];
                    for (int e = 0; e < exp_v[i]; e++) val = (val * x) % p;
                }
                hr[c] = (uint8_t)val;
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
    free(X);
    *out_dim = dim;
    *out_n = n;
    return H;
}

/* Exhaustive triorthogonality check on H (dim x N) over F_p */
typedef struct {
    int tid, nthreads;
    const uint8_t *H;
    int dim, n, p;
    uint64_t *b0; /* for p==3 bit-sliced */
    uint64_t *b1;
    int nwords;
    uint64_t bad_pairs;
    uint64_t bad_triples;
} TriArg;

static void *worker_triorth(void *varg) {
    TriArg *ta = (TriArg *)varg;
    int dim = ta->dim, n = ta->n, p = ta->p;
    uint64_t bp = 0, bt = 0;

    if (p == 3) {
        int nw = ta->nwords;
        for (int a = ta->tid; a < dim; a += ta->nthreads) {
            const uint64_t *a0 = ta->b0 + (size_t)a * (size_t)nw;
            const uint64_t *a1 = ta->b1 + (size_t)a * (size_t)nw;
            for (int b = a; b < dim; b++) {
                const uint64_t *b0 = ta->b0 + (size_t)b * (size_t)nw;
                const uint64_t *b1 = ta->b1 + (size_t)b * (size_t)nw;
                /* product ab mod 3: (1*1=1, 2*2=1, 1*2=2, 2*1=2) */
                uint64_t ab0[128], ab1[128];
                int psum = 0;
                for (int w = 0; w < nw; w++) {
                    uint64_t p0 = (a0[w] & b0[w]) | (a1[w] & b1[w]);
                    uint64_t p1 = (a0[w] & b1[w]) | (a1[w] & b0[w]);
                    ab0[w] = p0;
                    ab1[w] = p1;
                    psum += __builtin_popcountll(p0) + 2 * __builtin_popcountll(p1);
                }
                if (psum % 3 != 0) bp++;
                for (int c = b; c < dim; c++) {
                    const uint64_t *c0 = ta->b0 + (size_t)c * (size_t)nw;
                    const uint64_t *c1 = ta->b1 + (size_t)c * (size_t)nw;
                    int tsum = 0;
                    for (int w = 0; w < nw; w++) {
                        uint64_t t0 = (ab0[w] & c0[w]) | (ab1[w] & c1[w]);
                        uint64_t t1 = (ab0[w] & c1[w]) | (ab1[w] & c0[w]);
                        tsum += __builtin_popcountll(t0) + 2 * __builtin_popcountll(t1);
                    }
                    if (tsum % 3 != 0) bt++;
                }
            }
        }
    } else {
        uint8_t *ab = (uint8_t *)malloc((size_t)n);
        if (!ab) _exit(2);
        for (int a = ta->tid; a < dim; a += ta->nthreads) {
            const uint8_t *ha = ta->H + (size_t)a * (size_t)n;
            for (int b = a; b < dim; b++) {
                const uint8_t *hb = ta->H + (size_t)b * (size_t)n;
                uint64_t psum = 0;
                for (int i = 0; i < n; i++) {
                    uint8_t prod = (uint8_t)((ha[i] * hb[i]) % p);
                    ab[i] = prod;
                    psum += prod;
                }
                if (psum % (uint64_t)p != 0) bp++;
                for (int c = b; c < dim; c++) {
                    const uint8_t *hc = ta->H + (size_t)c * (size_t)n;
                    uint64_t tsum = 0;
                    for (int i = 0; i < n; i++) tsum += (uint64_t)ab[i] * (uint64_t)hc[i];
                    if (tsum % (uint64_t)p != 0) bt++;
                }
            }
        }
        free(ab);
    }
    ta->bad_pairs = bp;
    ta->bad_triples = bt;
    return NULL;
}

static void check_triorthogonality(const uint8_t *H, int dim, int n, int p, int nthreads) {
    uint64_t *b0 = NULL, *b1 = NULL;
    int nw = (n + 63) / 64;
    if (p == 3) {
        if (nw > 128) fail_msg(2, "N too large for bit-sliced triorth check");
        b0 = (uint64_t *)calloc((size_t)dim * (size_t)nw, sizeof(uint64_t));
        b1 = (uint64_t *)calloc((size_t)dim * (size_t)nw, sizeof(uint64_t));
        if (!b0 || !b1) fail_msg(2, "OOM in triorth");
        for (int r = 0; r < dim; r++) {
            const uint8_t *hr = H + (size_t)r * (size_t)n;
            for (int c = 0; c < n; c++) {
                if (hr[c] == 1) b0[(size_t)r * (size_t)nw + (size_t)(c / 64)] |= 1ULL << (c % 64);
                else if (hr[c] == 2) b1[(size_t)r * (size_t)nw + (size_t)(c / 64)] |= 1ULL << (c % 64);
            }
        }
    }
    pthread_t th[16];
    TriArg args[16];
    for (int t = 0; t < nthreads; t++) {
        args[t] = (TriArg){t, nthreads, H, dim, n, p, b0, b1, nw, 0, 0};
    }
    spawn_threads(th, nthreads, worker_triorth, args, sizeof(TriArg));
    uint64_t bp = 0, bt = 0;
    for (int t = 0; t < nthreads; t++) {
        bp += args[t].bad_pairs;
        bt += args[t].bad_triples;
    }
    free(b0);
    free(b1);
    uint64_t pairs = (uint64_t)dim * (uint64_t)(dim + 1) / 2ULL;
    uint64_t triples = (uint64_t)dim * (uint64_t)(dim + 1) * (uint64_t)(dim + 2) / 6ULL;
    printf("TRIORTH pairs=%" PRIu64 " triples=%" PRIu64 " bad_pairs=%" PRIu64 " bad_triples=%" PRIu64 "\n",
           pairs, triples, bp, bt);
    if (bp != 0 || bt != 0) fail_msg(4, "ambient RM space failed triorthogonality check");
}

/* Compute forward RREF of M (rows x cols) in-place; return rank and fill piv_cols[0..rk-1]. */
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
        int sc = INV_P[M[(size_t)rk * (size_t)cols + (size_t)c]];
        if (sc != 1) {
            for (int j = c; j < cols; j++) {
                M[(size_t)rk * (size_t)cols + (size_t)j] =
                    (uint8_t)((M[(size_t)rk * (size_t)cols + (size_t)j] * sc) % p);
            }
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

/* Verify that every row of G0 * P_g (where P_g maps col c -> perm_k[c]) lies in rowspace(G0_rref). */
static void verify_rowspace_invariance(const uint8_t *g0_orig, const uint8_t *g0_rref,
                                       const int *piv_cols, int rk, int rho, int n, int p,
                                       const int *perm_k, int gen_idx) {
    /* perm_k[c] = image of column c; so (v * P_g)[perm_k[c]] = v[c]. */
    uint8_t *row_buf = (uint8_t *)malloc((size_t)n);
    if (!row_buf) fail_msg(2, "OOM in rowspace invariance check");
    for (int r = 0; r < rho; r++) {
        const uint8_t *src = g0_orig + (size_t)r * (size_t)n;
        for (int c = 0; c < n; c++) row_buf[perm_k[c]] = src[c];
        for (int pr = 0; pr < rk; pr++) {
            int pc = piv_cols[pr];
            int f = row_buf[pc];
            if (!f) continue;
            int mf = p - f;
            const uint8_t *rr = g0_rref + (size_t)pr * (size_t)n;
            for (int j = pc; j < n; j++) {
                row_buf[j] = (uint8_t)((row_buf[j] + mf * rr[j]) % p);
            }
        }
        for (int c = 0; c < n; c++) {
            if (row_buf[c] != 0) {
                free(row_buf);
                fprintf(stderr, "engine_hash error: generator %d does NOT preserve rowspace(G0) (row %d, col %d)\n",
                        gen_idx, r, c);
                exit(4);
            }
        }
    }
    free(row_buf);
}

/* ------------------------------------------------------------------------- */
/* Canonical codeword storage & digit-by-digit verification                  */
/* ------------------------------------------------------------------------- */

typedef struct {
    int wt;
    int cols[MAX_W_LIM];
    int coefs[MAX_W_LIM];
    int logical_nz;
} Word;

static Word *WORDS = NULL;
static size_t WORDS_N = 0, WORDS_CAP = 0;
static pthread_mutex_t WORD_LOCK = PTHREAD_MUTEX_INITIALIZER;
static atomic_int STOP_FLAG = 0;
static atomic_int WORDS_OVERFLOW = 0;
static int STOP_ON_FIRST = 0;

static int cmp_word(const void *pa, const void *pb) {
    const Word *a = (const Word *)pa;
    const Word *b = (const Word *)pb;
    if (a->wt != b->wt) return a->wt - b->wt;
    for (int i = 0; i < a->wt; i++) {
        if (a->cols[i] != b->cols[i]) return a->cols[i] - b->cols[i];
    }
    for (int i = 0; i < a->wt; i++) {
        if (a->coefs[i] != b->coefs[i]) return a->coefs[i] - b->coefs[i];
    }
    return 0;
}

/* Verify working-index linear combination directly on G0_RAW (and G1_RAW if RM),
 * convert to canonical original 1-indexed labels, and record. Returns weight (0 if invalid). */
static int record_word_working(const int *wcols, const int *wcoefs, int cnt, int max_w) {
    int ucol[16], uval[16], u = 0;
    for (int i = 0; i < cnt; i++) {
        int c = wcols[i];
        int a = wcoefs[i] % P;
        if (a < 0) a += P;
        if (!a) continue;
        int found = -1;
        for (int j = 0; j < u; j++) {
            if (ucol[j] == c) {
                found = j;
                break;
            }
        }
        if (found >= 0) uval[found] = (uval[found] + a) % P;
        else {
            ucol[u] = c;
            uval[u] = a;
            u++;
        }
    }
    int fcol[MAX_W_LIM], fval[MAX_W_LIM], wt = 0;
    for (int j = 0; j < u; j++) {
        if (!uval[j]) continue;
        if (wt >= max_w) return 0;
        fcol[wt] = ucol[j];
        fval[wt] = uval[j];
        wt++;
    }
    if (wt == 0) return 0;

    /* Exact digit-by-digit verification against G0_RAW */
    for (int r = 0; r < RHO; r++) {
        int s = 0;
        const uint8_t *gr = G0_RAW + (size_t)r * (size_t)N_COLS;
        for (int j = 0; j < wt; j++) s += fval[j] * (int)gr[fcol[j]];
        if (s % P != 0) return 0;
    }

    int log_nz = 0;
    if (IS_RM && G1_RAW != NULL) {
        for (int r = 0; r < K_PUNC; r++) {
            int s = 0;
            const uint8_t *gr = G1_RAW + (size_t)r * (size_t)N_COLS;
            for (int j = 0; j < wt; j++) s += fval[j] * (int)gr[fcol[j]];
            if (s % P != 0) log_nz++;
        }
    }

    /* Convert to original 1-indexed labels, sort ascending by label, normalize first coeff = 1 */
    Word w;
    w.wt = wt;
    w.logical_nz = log_nz;
    for (int j = 0; j < wt; j++) {
        w.cols[j] = COL_LABEL[fcol[j]];
        w.coefs[j] = fval[j];
    }
    for (int i = 1; i < wt; i++) {
        int tc = w.cols[i], tv = w.coefs[i], j = i - 1;
        while (j >= 0 && w.cols[j] > tc) {
            w.cols[j + 1] = w.cols[j];
            w.coefs[j + 1] = w.coefs[j];
            j--;
        }
        w.cols[j + 1] = tc;
        w.coefs[j + 1] = tv;
    }
    int sc = INV_P[w.coefs[0]];
    for (int j = 0; j < wt; j++) w.coefs[j] = (w.coefs[j] * sc) % P;

    pthread_mutex_lock(&WORD_LOCK);
    if (WORDS_N == WORDS_CAP) {
        if (WORDS_CAP >= MAX_WORDS_STORE) {
            atomic_store_explicit(&WORDS_OVERFLOW, 1, memory_order_relaxed);
            atomic_store_explicit(&STOP_FLAG, 1, memory_order_relaxed);
            pthread_mutex_unlock(&WORD_LOCK);
            return 0;
        }
        size_t ncap = WORDS_CAP ? WORDS_CAP * 2 : 4096;
        if (ncap > MAX_WORDS_STORE) ncap = MAX_WORDS_STORE;
        Word *nw_buf = (Word *)realloc(WORDS, ncap * sizeof(Word));
        if (!nw_buf) {
            pthread_mutex_unlock(&WORD_LOCK);
            fail_msg(2, "OOM growing WORDS");
        }
        WORDS = nw_buf;
        WORDS_CAP = ncap;
    }
    WORDS[WORDS_N++] = w;
    if (STOP_ON_FIRST) atomic_store_explicit(&STOP_FLAG, 1, memory_order_relaxed);
    pthread_mutex_unlock(&WORD_LOCK);
    return wt;
}

/* ------------------------------------------------------------------------- */
/* SWAR & Bit-sliced F_3 primitives (FIRST-nonzero-entry canonicalization)   */
/* ------------------------------------------------------------------------- */

static inline uint64_t swar_add(uint64_t a, uint64_t b) {
    uint64_t s = a + b;
    uint64_t m = ((s + REP_128_MINUS_P) & REP_80) >> 7;
    return s - m * (uint64_t)P;
}

static inline void vec_add(uint64_t *dst, const uint64_t *a, const uint64_t *b) {
    for (int w = 0; w < NW; w++) dst[w] = swar_add(a[w], b[w]);
}

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

/* First-nonzero-entry normalization of byte-SWAR vector */
static inline int vec_canon_first(const uint64_t *v, uint64_t *out, uint64_t *out_h) {
    int first_val = 0;
    for (int w = 0; w < NW; w++) {
        if (v[w] != 0) {
            int tz = __builtin_ctzll(v[w]) & ~7;
            first_val = (int)((v[w] >> tz) & 0xFFULL);
            break;
        }
    }
    if (!first_val) return 0;
    int sc = INV_P[first_val];
    uint64_t h = 0x9e3779b97f4a7c15ULL;
    if (sc == 1) {
        for (int w = 0; w < NW; w++) {
            out[w] = v[w];
            h = mix64(h ^ (v[w] + 0x9e3779b97f4a7c15ULL * (uint64_t)(w + 1)));
        }
    } else {
        for (int w = 0; w < NW; w++) {
            uint64_t x = v[w], y = 0;
            for (int b = 0; b < 8; b++) {
                uint64_t d = (x >> (b * 8)) & 0xFFULL;
                y |= ((d * (uint64_t)sc) % (uint64_t)P) << (b * 8);
            }
            out[w] = y;
            h = mix64(h ^ (y + 0x9e3779b97f4a7c15ULL * (uint64_t)(w + 1)));
        }
    }
    *out_h = h;
    return 1;
}

static inline void f3_add(uint64_t a0, uint64_t a1, uint64_t b0, uint64_t b1, uint64_t *r0, uint64_t *r1) {
    uint64_t c = a0 ^ b0;
    uint64_t d = a1 ^ b1;
    *r0 = (a1 & b1) | (c & ~d);
    *r1 = (a0 & b0) | (d & ~c);
}

static inline int f3_canon_first128(uint64_t *r0, uint64_t *r1, uint64_t *s0, uint64_t *s1) {
    uint64_t nz0 = *r0 | *r1;
    if (nz0) {
        uint64_t lsb = nz0 & (~nz0 + 1ULL);
        if (*r1 & lsb) {
            uint64_t t = *r0; *r0 = *r1; *r1 = t;
            t = *s0; *s0 = *s1; *s1 = t;
        }
        return 1;
    }
    uint64_t nz1 = *s0 | *s1;
    if (nz1) {
        uint64_t lsb = nz1 & (~nz1 + 1ULL);
        if (*s1 & lsb) {
            uint64_t t = *s0; *s0 = *s1; *s1 = t;
        }
        return 1;
    }
    return 0;
}

static inline uint64_t swar5_add(uint64_t a, uint64_t b) {
    uint64_t s = a + b;
    uint64_t m = ((s + 0x3333333333333333ULL) & 0x8888888888888888ULL) >> 3;
    return s - m * 5ULL;
}

static inline uint64_t swar5_scale(uint64_t a, int sc) {
    if (sc == 1) return a;
    uint64_t a2 = swar5_add(a, a);
    if (sc == 2) return a2;
    if (sc == 3) return swar5_add(a2, a);
    return swar5_add(a2, a2);
}

static inline int canon5_first(uint64_t *r0, uint64_t *r1) {
    int first = 0;
    if (*r0) {
        int tz = __builtin_ctzll(*r0) & ~3;
        first = (int)((*r0 >> tz) & 0xFULL);
    } else if (*r1) {
        int tz = __builtin_ctzll(*r1) & ~3;
        first = (int)((*r1 >> tz) & 0xFULL);
    } else {
        return 0;
    }
    int sc = INV_P[first];
    if (sc != 1) {
        *r0 = swar5_scale(*r0, sc);
        *r1 = swar5_scale(*r1, sc);
    }
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Mode A: Full exact enumeration without symmetry (general open-addr HT)    */
/* Supports any p in {3,5,7}, rho <= 128, max_w <= 8                         */
/* ------------------------------------------------------------------------- */

typedef struct {
    int sz;
    int cols[4];
    int coefs[4];
} Combo;

typedef struct {
    uint64_t h; /* 0 = empty; occupied forces bit 63 = 1 */
    size_t combo_idx;
} HSlot;

static Combo *COMBOS = NULL;
static size_t COMBOS_N = 0, COMBOS_CAP = 0;
static Combo *ZERO_COMBOS = NULL;
static size_t ZERO_N = 0, ZERO_CAP = 0;
static HSlot *HT_FULL = NULL;
static size_t HT_FULL_MASK = 0;

static void add_zero_combo(const Combo *cb) {
    if (ZERO_N == ZERO_CAP) {
        if (ZERO_CAP > SIZE_MAX / 2U / sizeof(Combo)) fail_msg(5, "zero_combos size overflow");
        size_t ncap = ZERO_CAP ? ZERO_CAP * 2U : 64U;
        ZERO_COMBOS = (Combo *)realloc(ZERO_COMBOS, ncap * sizeof(Combo));
        if (!ZERO_COMBOS) fail_msg(2, "OOM zero_combos");
        ZERO_CAP = ncap;
    }
    ZERO_COMBOS[ZERO_N++] = *cb;
}

static size_t store_combo(const Combo *cb) {
    if (COMBOS_N == COMBOS_CAP) {
        if (COMBOS_CAP > SIZE_MAX / 2U / sizeof(Combo)) fail_msg(5, "combos size overflow");
        size_t ncap = COMBOS_CAP ? COMBOS_CAP * 2U : 4096U;
        COMBOS = (Combo *)realloc(COMBOS, ncap * sizeof(Combo));
        if (!COMBOS) fail_msg(2, "OOM combos");
        COMBOS_CAP = ncap;
    }
    size_t id = COMBOS_N;
    COMBOS[COMBOS_N++] = *cb;
    return id;
}

static void ht_full_init(size_t expected) {
    if (expected > (SIZE_MAX >> 2) / sizeof(HSlot)) fail_msg(5, "full HT size overflow");
    size_t cap = 1024;
    while (cap < expected * 2U + 64U) {
        if (cap > (SIZE_MAX >> 1) / sizeof(HSlot)) fail_msg(5, "full HT capacity overflow");
        cap <<= 1;
    }
    HT_FULL = (HSlot *)calloc(cap, sizeof(HSlot));
    if (!HT_FULL) fail_msg(2, "OOM full HT");
    HT_FULL_MASK = cap - 1U;
}

static inline void ht_full_insert(uint64_t h, size_t id) {
    if (COMBOS_N > HT_FULL_MASK) fail_msg(5, "full HT capacity exceeded");
    uint64_t k = h | (1ULL << 63);
    size_t idx = (size_t)h & HT_FULL_MASK;
    while (HT_FULL[idx].h != 0) idx = (idx + 1U) & HT_FULL_MASK;
    HT_FULL[idx].h = k;
    HT_FULL[idx].combo_idx = id;
}

static void match_combo_against_ht(const Combo *cb, const uint64_t *sum_vec, int max_w, int do_insert) {
    uint64_t vn[16], h;
    if (!vec_canon_first(sum_vec, vn, &h)) {
        record_word_working(cb->cols, cb->coefs, cb->sz, max_w);
        if (do_insert) add_zero_combo(cb);
        return;
    }
    uint64_t k = h | (1ULL << 63);
    for (size_t idx = (size_t)h & HT_FULL_MASK; HT_FULL[idx].h != 0; idx = (idx + 1U) & HT_FULL_MASK) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
        if (HT_FULL[idx].h == k) {
            const Combo *oc = &COMBOS[HT_FULL[idx].combo_idx];
            if (oc->sz + cb->sz <= max_w) {
                /* Combine cb + sc * oc for sc in 1..P-1 (record_word_working verifies exact G0*v == 0) */
                int cols[8], coefs[8];
                for (int i = 0; i < cb->sz; i++) { cols[i] = cb->cols[i]; coefs[i] = cb->coefs[i]; }
                for (int sc = 1; sc < P; sc++) {
                    for (int i = 0; i < oc->sz; i++) {
                        cols[cb->sz + i] = oc->cols[i];
                        coefs[cb->sz + i] = (oc->coefs[i] * sc) % P;
                    }
                    record_word_working(cols, coefs, cb->sz + oc->sz, max_w);
                    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
                }
            }
        }
    }
    if (do_insert) {
        size_t id = store_combo(cb);
        ht_full_insert(h, id);
    }
}

static void enum_combos_rec(int target_sz, int depth, int start_c, Combo *cb,
                            const uint64_t *cur_sum, int max_w, int do_insert) {
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
    if (depth == target_sz) {
        match_combo_against_ht(cb, cur_sum, max_w, do_insert);
        return;
    }
    uint64_t nxt[16];
    int rem = target_sz - depth - 1;
    for (int c = start_c; c <= N_COLS - 1 - rem; c++) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
        cb->cols[depth] = c;
        int a_max = (depth == 0) ? 1 : (P - 1);
        for (int a = 1; a <= a_max; a++) {
            cb->coefs[depth] = a;
            if (depth == 0) {
                memcpy(nxt, COL_SWAR + ((size_t)c * (size_t)P + (size_t)a) * (size_t)NW, (size_t)NW * sizeof(uint64_t));
            } else {
                vec_add(nxt, cur_sum, COL_SWAR + ((size_t)c * (size_t)P + (size_t)a) * (size_t)NW);
            }
            enum_combos_rec(target_sz, depth + 1, c + 1, cb, nxt, max_w, do_insert);
            if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
        }
    }
}

static void run_full_no_symmetry(int max_w) {
    int a_max = (max_w + 1) / 2;
    int a_store = max_w / 2;
    size_t est = 16;
    size_t binom = 1;
    size_t p1pow = 1;
    for (int s = 1; s <= a_store; s++) {
        if (N_COLS - s + 1 <= 0) break;
        if (binom > SIZE_MAX / (size_t)(N_COLS - s + 1)) fail_msg(5, "combo estimate overflow");
        binom = binom * (size_t)(N_COLS - s + 1) / (size_t)s;
        if (s > 1) {
            if (p1pow > SIZE_MAX / (size_t)(P - 1)) fail_msg(5, "combo estimate overflow");
            p1pow *= (size_t)(P - 1);
        }
        if (p1pow > 0 && binom > (SIZE_MAX - est) / p1pow) fail_msg(5, "combo estimate overflow");
        est += binom * p1pow;
    }
    ht_full_init(est);
    uint64_t zero_v[16] = {0};
    for (int sz = 1; sz <= a_max; sz++) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
        Combo cb;
        cb.sz = sz;
        enum_combos_rec(sz, 0, 0, &cb, zero_v, max_w, sz <= a_store);
    }
    /* Pairwise combinations of zero-sum combos */
    for (size_t i = 0; i < ZERO_N && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); i++) {
        for (size_t j = i + 1; j < ZERO_N && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); j++) {
            if (ZERO_COMBOS[i].sz + ZERO_COMBOS[j].sz <= max_w) {
                int cols[8], coefs[8];
                for (int t = 0; t < ZERO_COMBOS[i].sz; t++) {
                    cols[t] = ZERO_COMBOS[i].cols[t];
                    coefs[t] = ZERO_COMBOS[i].coefs[t];
                }
                for (int sc = 1; sc < P; sc++) {
                    for (int t = 0; t < ZERO_COMBOS[j].sz; t++) {
                        cols[ZERO_COMBOS[i].sz + t] = ZERO_COMBOS[j].cols[t];
                        coefs[ZERO_COMBOS[i].sz + t] = (ZERO_COMBOS[j].coefs[t] * sc) % P;
                    }
                    record_word_working(cols, coefs, ZERO_COMBOS[i].sz + ZERO_COMBOS[j].sz, max_w);
                    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
                }
            }
        }
    }
    free(HT_FULL); HT_FULL = NULL;
    free(COMBOS); COMBOS = NULL; COMBOS_N = COMBOS_CAP = 0;
    free(ZERO_COMBOS); ZERO_COMBOS = NULL; ZERO_N = ZERO_CAP = 0;
}

/* ------------------------------------------------------------------------- */
/* Mode B: Orbit-reduced exact MITM for W <= 5 (general p in {3,5,7})        */
/* Table = all 1..2-col combos; Probes = leader[oi] + (0..2 cols > leader)   */
/* ------------------------------------------------------------------------- */

typedef struct {
    uint64_t h; /* bit 63 = 1 when occupied */
    uint32_t info; /* (c1 << 17) | (c2 << 4) | a2; a2==0 means weight-1 (c1 only) */
} OrbSlot;

static OrbSlot *ORB_HT = NULL;
static size_t ORB_HT_MASK = 0;

static void orb_ht_init(size_t expected) {
    if (expected > (SIZE_MAX >> 2) / sizeof(OrbSlot)) fail_msg(5, "orb HT size overflow");
    size_t cap = 1024;
    while (cap < expected * 2U + 64U) {
        if (cap > (SIZE_MAX >> 1) / sizeof(OrbSlot)) fail_msg(5, "orb HT capacity overflow");
        cap <<= 1;
    }
    ORB_HT = (OrbSlot *)calloc(cap, sizeof(OrbSlot));
    if (!ORB_HT) fail_msg(2, "OOM orb HT");
    ORB_HT_MASK = cap - 1U;
}

static inline void orb_ht_insert(uint64_t h, uint32_t info) {
    uint64_t k = h | (1ULL << 63);
    size_t idx = (size_t)h & ORB_HT_MASK;
    while (ORB_HT[idx].h != 0) idx = (idx + 1) & ORB_HT_MASK;
    ORB_HT[idx].h = k;
    ORB_HT[idx].info = info;
}

static void probe_orb_ht_w5(const uint64_t *v, const int *lcols, const int *lcoefs, int lcnt, int max_w) {
    uint64_t vn[16], h;
    if (!vec_canon_first(v, vn, &h)) {
        record_word_working(lcols, lcoefs, lcnt, max_w);
        return;
    }
    uint64_t k = h | (1ULL << 63);
    for (size_t idx = (size_t)h & ORB_HT_MASK; ORB_HT[idx].h != 0; idx = (idx + 1) & ORB_HT_MASK) {
        if (ORB_HT[idx].h == k) {
            uint32_t info = ORB_HT[idx].info;
            int b1 = (int)(info >> 17);
            int b2 = (int)((info >> 4) & 0x1FFFU);
            int ba2 = (int)(info & 0xFU);
            int rcnt = (ba2 == 0) ? 1 : 2;
            if (lcnt + rcnt > max_w) continue;
            int cols[6], coefs[6];
            for (int t = 0; t < lcnt; t++) { cols[t] = lcols[t]; coefs[t] = lcoefs[t]; }
            for (int sc = 1; sc < P; sc++) {
                cols[lcnt] = b1; coefs[lcnt] = sc;
                if (rcnt == 2) { cols[lcnt + 1] = b2; coefs[lcnt + 1] = (ba2 * sc) % P; }
                record_word_working(cols, coefs, lcnt + rcnt, max_w);
            }
        }
    }
}

typedef struct { int tid, nthreads, max_w; } W5Arg;

static void *worker_orb_w5(void *varg) {
    W5Arg *a = (W5Arg *)varg;
    uint64_t v1[16], v2[16];
    size_t work_idx = 0;
    for (int oi = 0; oi < NUM_ORBITS; oi++) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
        int x0 = ORB_START[oi];
        const uint64_t *cx0 = COL_SWAR + ((size_t)x0 * (size_t)P + 1U) * (size_t)NW;
        if (oi % a->nthreads == a->tid) {
            int lc[1] = {x0}, lv[1] = {1};
            probe_orb_ht_w5(cx0, lc, lv, 1, a->max_w);
        }
        if (a->max_w <= 3) continue;
        for (int c1 = x0 + 1; c1 < N_COLS; c1++) {
            if ((work_idx++) % (size_t)a->nthreads != (size_t)a->tid) continue;
            if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
            for (int a1 = 1; a1 < P; a1++) {
                vec_add(v1, cx0, COL_SWAR + ((size_t)c1 * (size_t)P + (size_t)a1) * (size_t)NW);
                int lc2[2] = {x0, c1}, lv2[2] = {1, a1};
                probe_orb_ht_w5(v1, lc2, lv2, 2, a->max_w);
                if (a->max_w <= 4) continue;
                for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
                    for (int a2 = 1; a2 < P; a2++) {
                        vec_add(v2, v1, COL_SWAR + ((size_t)c2 * (size_t)P + (size_t)a2) * (size_t)NW);
                        int lc3[3] = {x0, c1, c2}, lv3[3] = {1, a1, a2};
                        probe_orb_ht_w5(v2, lc3, lv3, 3, a->max_w);
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_orb_w5(int max_w, int nthreads) {
    size_t n_pairs = (size_t)N_COLS + ((max_w >= 2) ? (size_t)N_COLS * (size_t)(N_COLS - 1) / 2U * (size_t)(P - 1) : 0U);
    orb_ht_init(n_pairs);
    uint64_t vn[16], vs[16], h;
    for (int c1 = 0; c1 < N_COLS && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); c1++) {
        if (vec_canon_first(COL_SWAR + ((size_t)c1 * (size_t)P + 1U) * (size_t)NW, vn, &h)) {
            orb_ht_insert(h, ((uint32_t)c1 << 17));
        } else {
            int cols[1] = {c1}, coefs[1] = {1};
            record_word_working(cols, coefs, 1, max_w);
        }
    }
    if (max_w >= 2 && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) {
        for (int c1 = 0; c1 < N_COLS && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); c1++) {
            const uint64_t *v1 = COL_SWAR + ((size_t)c1 * (size_t)P + 1U) * (size_t)NW;
            for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                for (int a2 = 1; a2 < P; a2++) {
                    vec_add(vs, v1, COL_SWAR + ((size_t)c2 * (size_t)P + (size_t)a2) * (size_t)NW);
                    if (vec_canon_first(vs, vn, &h)) {
                        orb_ht_insert(h, ((uint32_t)c1 << 17) | ((uint32_t)c2 << 4) | (uint32_t)a2);
                    } else {
                        int cols[2] = {c1, c2}, coefs[2] = {1, a2};
                        record_word_working(cols, coefs, 2, max_w);
                    }
                }
            }
        }
    }
    if (!atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) {
        pthread_t th[16];
        W5Arg args[16];
        for (int t = 0; t < nthreads; t++) args[t] = (W5Arg){t, nthreads, max_w};
        spawn_threads(th, nthreads, worker_orb_w5, args, sizeof(W5Arg));
    }
    free(ORB_HT); ORB_HT = NULL;
}

/* ------------------------------------------------------------------------- */
/* Mode C: Orbit-reduced F_3 bit-sliced W=6 (d=7) with 4-hash Bloom + HT     */
/* Hugepage-backed Bloom + 64-slot prefetch pipeline + exact verification    */
/* ------------------------------------------------------------------------- */

static uint64_t *F3_BLOOM = NULL;
static uint64_t F3_BMASK = 0;

static inline void f3_bset(uint64_t idx) {
    __atomic_fetch_or(&F3_BLOOM[idx >> 6], 1ULL << (idx & 63U), __ATOMIC_RELAXED);
}
static inline int f3_btest(uint64_t idx) {
    return (int)((F3_BLOOM[idx >> 6] >> (idx & 63U)) & 1ULL);
}

static inline void f3_hash6(uint64_t r0, uint64_t r1, uint64_t s0, uint64_t s1,
                            uint64_t *h1, uint64_t *h2, uint64_t *h3, uint64_t *h4,
                            uint64_t *h5, uint64_t *h6) {
    uint64_t a = mix64((r0 * 0x9e3779b97f4a7c15ULL) ^ (r1 * 0xbf58476d1ce4e5b9ULL) ^
                       (s0 * 0x94d049bb133111ebULL) ^ (s1 * 0x517cc1b727220a95ULL));
    uint64_t b = mix64((r1 * 0x94d049bb133111ebULL) ^ (s0 * 0x9e3779b97f4a7c15ULL) ^
                       (r0 * 0x517cc1b727220a95ULL) ^ (s1 * 0xbf58476d1ce4e5b9ULL));
    *h1 = a; *h2 = b;
    *h3 = a + b * 0x9e3779b97f4a7c15ULL;
    *h4 = b + a * 0xbf58476d1ce4e5b9ULL;
    *h5 = a + b * 0x94d049bb133111ebULL;
    *h6 = b + a * 0x517cc1b727220a95ULL;
}

typedef struct { uint64_t r0, r1, s0, s1; int i, j, k; uint8_t aj, ak; } F3Cand;
static F3Cand *F3_CANDS = NULL;
static size_t F3_CANDS_N = 0, F3_CANDS_CAP = 0;
static atomic_int F3_OVERFLOW = 0;
static pthread_mutex_t F3_LOCK = PTHREAD_MUTEX_INITIALIZER;

typedef struct { uint64_t r0, r1, s0, s1; uint32_t idx; } F3Slot;
static F3Slot *F3_HT = NULL;
static size_t F3_HT_MASK = 0;

typedef struct { int tid, nthreads; } ThrArg;

static uint8_t IS_LEADER[MAX_N];

/* Check 4-leader Case 2 for weight-6 words: x0 + a1*u1 + a2*u2 + a3*u3 + B2 = 0 (all 4 leaders distinct) */
static void run_case2_leaders4_w6(int max_w) {
    if (NUM_ORBITS < 4) return;
    /* Build exact open-addressing hash table of ALL 2-column combos B2 */
    size_t n_pairs = (size_t)N_COLS * (size_t)(N_COLS - 1) / 2U * (size_t)(P - 1);
    orb_ht_init(n_pairs + 16U);
    uint64_t vn[16], vs[16], h;
    for (int c1 = 0; c1 < N_COLS; c1++) {
        const uint64_t *v1 = COL_SWAR + ((size_t)c1 * (size_t)P + 1U) * (size_t)NW;
        for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
            for (int a2 = 1; a2 < P; a2++) {
                vec_add(vs, v1, COL_SWAR + ((size_t)c2 * (size_t)P + (size_t)a2) * (size_t)NW);
                if (vec_canon_first(vs, vn, &h)) {
                    orb_ht_insert(h, ((uint32_t)c1 << 17) | ((uint32_t)c2 << 4) | (uint32_t)a2);
                }
            }
        }
    }
    uint64_t s1[16], s2[16], s3[16];
    for (int o0 = 0; o0 < NUM_ORBITS && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); o0++) {
        int x0 = ORB_START[o0];
        const uint64_t *v0 = COL_SWAR + ((size_t)x0 * (size_t)P + 1U) * (size_t)NW;
        for (int o1 = o0 + 1; o1 < NUM_ORBITS && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); o1++) {
            int x1 = ORB_START[o1];
            for (int a1 = 1; a1 < P; a1++) {
                vec_add(s1, v0, COL_SWAR + ((size_t)x1 * (size_t)P + (size_t)a1) * (size_t)NW);
                for (int o2 = o1 + 1; o2 < NUM_ORBITS && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); o2++) {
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
    free(ORB_HT); ORB_HT = NULL;
}

static void *worker_f3_fill(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    size_t work = 0;
    for (int oi = 0; oi < NUM_ORBITS; oi++) {
        int x0 = ORB_START[oi];
        uint64_t x00 = F3_B0_0[x0], x01 = F3_B1_0[x0], x00h = F3_B0_1[x0], x01h = F3_B1_1[x0];
        for (int c1 = x0 + 1; c1 < N_COLS; c1++) {
            if ((work++) % (size_t)a->nthreads != (size_t)a->tid) continue;
            uint64_t a0 = F3_B0_0[c1], a1 = F3_B1_0[c1], a0h = F3_B0_1[c1], a1h = F3_B1_1[c1];
            for (int s1f = 0; s1f < 2; s1f++) {
                uint64_t t0, t1, t0h, t1h;
                f3_add(x00, x01, s1f ? a1 : a0, s1f ? a0 : a1, &t0, &t1);
                f3_add(x00h, x01h, s1f ? a1h : a0h, s1f ? a0h : a1h, &t0h, &t1h);
                for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                    uint64_t b0 = F3_B0_0[c2], b1 = F3_B1_0[c2], b0h = F3_B0_1[c2], b1h = F3_B1_1[c2];
                    for (int s2f = 0; s2f < 2; s2f++) {
                        uint64_t r0, r1, s0, s1;
                        f3_add(t0, t1, s2f ? b1 : b0, s2f ? b0 : b1, &r0, &r1);
                        f3_add(t0h, t1h, s2f ? b1h : b0h, s2f ? b0h : b1h, &s0, &s1);
                        if (f3_canon_first128(&r0, &r1, &s0, &s1)) {
                            uint64_t h1, h2, h3, h4, h5, h6; f3_hash6(r0, r1, s0, s1, &h1, &h2, &h3, &h4, &h5, &h6);
                            f3_bset(h1 & F3_BMASK); f3_bset(h2 & F3_BMASK); f3_bset(h3 & F3_BMASK);
                            f3_bset(h4 & F3_BMASK); f3_bset(h5 & F3_BMASK); f3_bset(h6 & F3_BMASK);
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

typedef struct {
    uint64_t r0, r1, s0, s1, h1;
    int i, j, k;
    uint8_t aj, ak;
} F3Pipe;

#define F3_PIPE_N 64
#define F3_PIPE_MASK (F3_PIPE_N - 1)

static inline void f3_pipe_finish(const F3Pipe *it) {
    if (!f3_btest(it->h1 & F3_BMASK)) return;
    uint64_t b = mix64((it->r1 * 0x94d049bb133111ebULL) ^ (it->s0 * 0x9e3779b97f4a7c15ULL) ^
                       (it->r0 * 0x517cc1b727220a95ULL) ^ (it->s1 * 0xbf58476d1ce4e5b9ULL));
    if (!f3_btest(b & F3_BMASK)) return;
    uint64_t h3 = it->h1 + b * 0x9e3779b97f4a7c15ULL;
    if (!f3_btest(h3 & F3_BMASK)) return;
    uint64_t h4 = b + it->h1 * 0xbf58476d1ce4e5b9ULL;
    if (!f3_btest(h4 & F3_BMASK)) return;
    uint64_t h5 = it->h1 + b * 0x94d049bb133111ebULL;
    if (!f3_btest(h5 & F3_BMASK)) return;
    uint64_t h6 = b + it->h1 * 0x517cc1b727220a95ULL;
    if (!f3_btest(h6 & F3_BMASK)) return;
    pthread_mutex_lock(&F3_LOCK);
    if (F3_CANDS_N < F3_CANDS_CAP) {
        F3_CANDS[F3_CANDS_N++] = (F3Cand){it->r0, it->r1, it->s0, it->s1, it->i, it->j, it->k, it->aj, it->ak};
    } else {
        atomic_store_explicit(&F3_OVERFLOW, 1, memory_order_relaxed);
    }
    pthread_mutex_unlock(&F3_LOCK);
}

static atomic_int F3_NEXT_I = 0;

static void *worker_f3_probe(void *varg) {
    (void)varg;
    F3Pipe pipe[F3_PIPE_N];
    uint32_t head = 0, count = 0;
    for (;;) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed) ||
            atomic_load_explicit(&F3_OVERFLOW, memory_order_relaxed)) break;
        int i = atomic_fetch_add_explicit(&F3_NEXT_I, 1, memory_order_relaxed);
        if (i >= N_COLS) break;
        /* Zero-self-match split: skip leader i here; Case 2 (4-leader combos) covers when all 3 of u1,u2,u3 are leaders */
        if (IS_LEADER[i]) continue;
        uint64_t i0 = F3_B0_0[i], i1 = F3_B1_0[i], i0h = F3_B0_1[i], i1h = F3_B1_1[i];
        for (int j = i + 1; j < N_COLS; j++) {
            uint64_t j0 = F3_B0_0[j], j1 = F3_B1_0[j], j0h = F3_B0_1[j], j1h = F3_B1_1[j];
            for (int aj = 0; aj < 2; aj++) {
                uint64_t s0, s1, s0h, s1h;
                f3_add(i0, i1, aj ? j1 : j0, aj ? j0 : j1, &s0, &s1);
                f3_add(i0h, i1h, aj ? j1h : j0h, aj ? j0h : j1h, &s0h, &s1h);
                for (int k = j + 1; k < N_COLS; k++) {
                    uint64_t k0 = F3_B0_0[k], k1 = F3_B1_0[k], k0h = F3_B0_1[k], k1h = F3_B1_1[k];
                    for (int ak = 0; ak < 2; ak++) {
                        uint64_t r0, r1, r0h, r1h;
                        f3_add(s0, s1, ak ? k1 : k0, ak ? k0 : k1, &r0, &r1);
                        f3_add(s0h, s1h, ak ? k1h : k0h, ak ? k0h : k1h, &r0h, &r1h);
                        if (f3_canon_first128(&r0, &r1, &r0h, &r1h)) {
                            uint64_t h1 = mix64((r0 * 0x9e3779b97f4a7c15ULL) ^ (r1 * 0xbf58476d1ce4e5b9ULL) ^
                                                (r0h * 0x94d049bb133111ebULL) ^ (r1h * 0x517cc1b727220a95ULL));
                            __builtin_prefetch(&F3_BLOOM[(h1 & F3_BMASK) >> 6], 0, 0);
                            if (count == F3_PIPE_N) f3_pipe_finish(&pipe[head]);
                            else count++;
                            pipe[head] = (F3Pipe){r0, r1, r0h, r1h, h1, i, j, k,
                                                  (uint8_t)(aj ? 2 : 1), (uint8_t)(ak ? 2 : 1)};
                            head = (head + 1U) & F3_PIPE_MASK;
                        }
                    }
                }
            }
        }
    }
    uint32_t start = (count == F3_PIPE_N) ? head : 0;
    for (uint32_t q = 0; q < count; q++) f3_pipe_finish(&pipe[(start + q) & F3_PIPE_MASK]);
    return NULL;
}

static void f3_check_lhs(uint64_t r0, uint64_t r1, uint64_t s0, uint64_t s1,
                         int x0, int c1, int c2, int a1, int a2) {
    if (!f3_canon_first128(&r0, &r1, &s0, &s1)) return;
    uint64_t h1, h2, h3, h4, h5, h6; f3_hash6(r0, r1, s0, s1, &h1, &h2, &h3, &h4, &h5, &h6);
    for (size_t slot = (size_t)h1 & F3_HT_MASK; F3_HT[slot].idx != 0xFFFFFFFFU; slot = (slot + 1U) & F3_HT_MASK) {
        if (F3_HT[slot].r0 == r0 && F3_HT[slot].r1 == r1 && F3_HT[slot].s0 == s0 && F3_HT[slot].s1 == s1) {
            F3Cand c = F3_CANDS[F3_HT[slot].idx];
            for (int sc = 1; sc <= 2; sc++) {
                int cols[6], coefs[6], cnt = 0;
                cols[cnt] = x0; coefs[cnt] = 1; cnt++;
                if (c1 >= 0) { cols[cnt] = c1; coefs[cnt] = a1; cnt++; }
                if (c2 >= 0) { cols[cnt] = c2; coefs[cnt] = a2; cnt++; }
                cols[cnt] = c.i; coefs[cnt] = sc; cnt++;
                if (c.j >= 0) { cols[cnt] = c.j; coefs[cnt] = (c.aj * sc) % 3; cnt++; }
                if (c.k >= 0) { cols[cnt] = c.k; coefs[cnt] = (c.ak * sc) % 3; cnt++; }
                record_word_working(cols, coefs, cnt, 6);
            }
        }
    }
}

static void *worker_f3_verify(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    size_t work = 0;
    for (int oi = 0; oi < NUM_ORBITS; oi++) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
        int x0 = ORB_START[oi];
        uint64_t x00 = F3_B0_0[x0], x01 = F3_B1_0[x0], x00h = F3_B0_1[x0], x01h = F3_B1_1[x0];
        if (oi % a->nthreads == a->tid) f3_check_lhs(x00, x01, x00h, x01h, x0, -1, -1, 0, 0);
        for (int c1 = x0 + 1; c1 < N_COLS; c1++) {
            if ((work++) % (size_t)a->nthreads != (size_t)a->tid) continue;
            if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
            uint64_t a0 = F3_B0_0[c1], a1 = F3_B1_0[c1], a0h = F3_B0_1[c1], a1h = F3_B1_1[c1];
            for (int s1f = 0; s1f < 2; s1f++) {
                uint64_t t0, t1, t0h, t1h;
                f3_add(x00, x01, s1f ? a1 : a0, s1f ? a0 : a1, &t0, &t1);
                f3_add(x00h, x01h, s1f ? a1h : a0h, s1f ? a0h : a1h, &t0h, &t1h);
                f3_check_lhs(t0, t1, t0h, t1h, x0, c1, -1, s1f ? 2 : 1, 0);
                for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                    uint64_t b0 = F3_B0_0[c2], b1 = F3_B1_0[c2], b0h = F3_B0_1[c2], b1h = F3_B1_1[c2];
                    for (int s2f = 0; s2f < 2; s2f++) {
                        uint64_t r0, r1, s0, s1;
                        f3_add(t0, t1, s2f ? b1 : b0, s2f ? b0 : b1, &r0, &r1);
                        f3_add(t0h, t1h, s2f ? b1h : b0h, s2f ? b0h : b1h, &s0, &s1);
                        f3_check_lhs(r0, r1, s0, s1, x0, c1, c2, s1f ? 2 : 1, s2f ? 2 : 1);
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_orb_f3_w6(int nthreads) {
    /* Exhaustively check all weights <= 5 first */
    run_orb_w5(5, nthreads);
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
    /* Case 2 for weight 6: 4 distinct orbit leaders + 2 columns */
    run_case2_leaders4_w6(6);
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;

    uint64_t est = 0;
    for (int oi = 0; oi < NUM_ORBITS; oi++) {
        uint64_t rem = (uint64_t)(N_COLS - ORB_START[oi] - 1);
        est += 2ULL * rem * (rem > 0 ? rem - 1ULL : 0ULL);
    }
    unsigned blog = 25U;
    while (blog < 35U && (1ULL << blog) < est * 48ULL) blog++;
    F3_BMASK = (1ULL << blog) - 1ULL;
    size_t bbytes = (size_t)(1ULL << (blog - 3U));
    void *ptr = NULL;
    if (posix_memalign(&ptr, 2U * 1024U * 1024U, bbytes) != 0) fail_msg(2, "OOM F3 Bloom");
    F3_BLOOM = (uint64_t *)ptr;
#ifdef MADV_HUGEPAGE
    (void)madvise(F3_BLOOM, bbytes, MADV_HUGEPAGE);
#endif
    memset(F3_BLOOM, 0, bbytes);
    F3_CANDS_CAP = 30000000;
    F3_CANDS_N = 0;
    atomic_store_explicit(&F3_OVERFLOW, 0, memory_order_relaxed);
    atomic_store_explicit(&F3_NEXT_I, 0, memory_order_relaxed);
    F3_CANDS = (F3Cand *)malloc(F3_CANDS_CAP * sizeof(F3Cand));
    if (!F3_CANDS) fail_msg(2, "OOM F3_CANDS");

    pthread_t th[16];
    ThrArg args[16];
    for (int t = 0; t < nthreads; t++) args[t] = (ThrArg){t, nthreads};
    spawn_threads(th, nthreads, worker_f3_fill, args, sizeof(ThrArg));
    spawn_threads(th, nthreads, worker_f3_probe, args, sizeof(ThrArg));
    if (atomic_load_explicit(&F3_OVERFLOW, memory_order_relaxed)) fail_msg(5, "F3 candidate buffer overflow (fail closed)");

    if (F3_CANDS_N > 0) {
        if (F3_CANDS_N >= 0xFFFFFFFFULL) fail_msg(5, "F3 candidate count exceeds uint32_t index limit");
        size_t cap = 1024;
        while (cap < F3_CANDS_N * 2U + 64U) cap <<= 1;
        F3_HT = (F3Slot *)malloc(cap * sizeof(F3Slot));
        if (!F3_HT) fail_msg(2, "OOM F3_HT");
        for (size_t i = 0; i < cap; i++) F3_HT[i].idx = 0xFFFFFFFFU;
        F3_HT_MASK = cap - 1U;
        for (size_t i = 0; i < F3_CANDS_N; i++) {
            uint64_t h1, h2, h3, h4, h5, h6;
            f3_hash6(F3_CANDS[i].r0, F3_CANDS[i].r1, F3_CANDS[i].s0, F3_CANDS[i].s1, &h1, &h2, &h3, &h4, &h5, &h6);
            size_t slot = (size_t)h1 & F3_HT_MASK;
            while (F3_HT[slot].idx != 0xFFFFFFFFU) slot = (slot + 1U) & F3_HT_MASK;
            F3_HT[slot] = (F3Slot){F3_CANDS[i].r0, F3_CANDS[i].r1, F3_CANDS[i].s0, F3_CANDS[i].s1, (uint32_t)i};
        }
        spawn_threads(th, nthreads, worker_f3_verify, args, sizeof(ThrArg));
        free(F3_HT); F3_HT = NULL;
    }
    free(F3_BLOOM); F3_BLOOM = NULL;
    free(F3_CANDS); F3_CANDS = NULL;
}

/* ------------------------------------------------------------------------- */
/* Mode D: Orbit-reduced F_5 nibble-SWAR W=6,7 (d=7,8) with 4-hash Bloom+HT  */
/* ------------------------------------------------------------------------- */

static uint64_t *F5_BLOOM = NULL;
static uint64_t F5_BMASK = 0;

static inline void f5_bset(uint64_t idx) {
    __atomic_fetch_or(&F5_BLOOM[idx >> 6], 1ULL << (idx & 63U), __ATOMIC_RELAXED);
}
static inline int f5_btest(uint64_t idx) {
    return (int)((F5_BLOOM[idx >> 6] >> (idx & 63U)) & 1ULL);
}
static inline void f5_hash4(uint64_t r0, uint64_t r1, uint64_t *h1, uint64_t *h2, uint64_t *h3, uint64_t *h4) {
    uint64_t a = mix64(r0 * 0x9e3779b97f4a7c15ULL ^ (r1 + 0x517cc1b727220a95ULL));
    uint64_t b = mix64(r1 * 0xbf58476d1ce4e5b9ULL ^ (r0 + 0x94d049bb133111ebULL));
    *h1 = a; *h2 = b;
    *h3 = a + b * 0x9e3779b97f4a7c15ULL;
    *h4 = b + a * 0xbf58476d1ce4e5b9ULL;
}

typedef struct { uint64_t r0, r1; int x0, c1, c2, c3; uint8_t a1, a2, a3; } F5Cand;
static F5Cand *F5_CANDS = NULL;
static size_t F5_CANDS_N = 0, F5_CANDS_CAP = 0;
static atomic_int F5_OVERFLOW = 0;
static pthread_mutex_t F5_LOCK = PTHREAD_MUTEX_INITIALIZER;
typedef struct { uint64_t r0, r1; uint32_t idx; } F5Slot;
static F5Slot *F5_HT = NULL;
static size_t F5_HT_MASK = 0;
static int F5_MAX_W = 7;

/* Mode D: Orbit-reduced F_5 nibble-SWAR W=6,7 (d=7,8) with 4-hash Bloom+HT
 * Uses zero-self-match split:
 *   1. run_orb_w5(5) covers weights 1..5
 *   2. Case 2 (4 leaders + B2) covers weight-6 words with 4 leaders
 *   3. Bloom of B3 (IS_LEADER[i]==0 for W=6; ALL i for W=7 where LHS has 4 cols > 3 cols!)
 */
static int F5_SKIP_LEADER_I = 0;

static void *worker_f5_fill(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    for (int i = a->tid; i < N_COLS; i += a->nthreads) {
        if (F5_SKIP_LEADER_I && IS_LEADER[i]) continue;
        uint64_t i0 = F5_C0[i][1], i1 = F5_C1[i][1];
        for (int j = i + 1; j < N_COLS; j++) {
            for (int aj = 1; aj < 5; aj++) {
                uint64_t s0 = swar5_add(i0, F5_C0[j][aj]);
                uint64_t s1 = swar5_add(i1, F5_C1[j][aj]);
                for (int k = j + 1; k < N_COLS; k++) {
                    for (int ak = 1; ak < 5; ak++) {
                        uint64_t r0 = swar5_add(s0, F5_C0[k][ak]);
                        uint64_t r1 = swar5_add(s1, F5_C1[k][ak]);
                        if (canon5_first(&r0, &r1)) {
                            uint64_t h1, h2, h3, h4; f5_hash4(r0, r1, &h1, &h2, &h3, &h4);
                            f5_bset(h1 & F5_BMASK); f5_bset(h2 & F5_BMASK); f5_bset(h3 & F5_BMASK); f5_bset(h4 & F5_BMASK);
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

typedef struct { uint64_t r0, r1, h1; int x0, c1, c2, c3; uint8_t a1, a2, a3; } F5Pipe;
#define F5_PIPE_N 64
#define F5_PIPE_MASK (F5_PIPE_N - 1)

static inline void f5_pipe_finish(const F5Pipe *it) {
    if (!f5_btest(it->h1 & F5_BMASK)) return;
    uint64_t b = mix64(it->r1 * 0xbf58476d1ce4e5b9ULL ^ (it->r0 + 0x94d049bb133111ebULL));
    if (!f5_btest(b & F5_BMASK)) return;
    uint64_t h3 = it->h1 + b * 0x9e3779b97f4a7c15ULL;
    if (!f5_btest(h3 & F5_BMASK)) return;
    uint64_t h4 = b + it->h1 * 0xbf58476d1ce4e5b9ULL;
    if (!f5_btest(h4 & F5_BMASK)) return;
    pthread_mutex_lock(&F5_LOCK);
    if (F5_CANDS_N < F5_CANDS_CAP) {
        F5_CANDS[F5_CANDS_N++] = (F5Cand){it->r0, it->r1, it->x0, it->c1, it->c2, it->c3, it->a1, it->a2, it->a3};
    } else {
        atomic_store_explicit(&F5_OVERFLOW, 1, memory_order_relaxed);
    }
    pthread_mutex_unlock(&F5_LOCK);
}

static inline void f5_submit(F5Pipe *pipe, uint32_t *head, uint32_t *count,
                             uint64_t r0, uint64_t r1, int x0, int c1, int c2, int c3,
                             uint8_t a1, uint8_t a2, uint8_t a3) {
    if (!canon5_first(&r0, &r1)) {
        int cols[4], coefs[4], cnt = 0;
        cols[cnt] = x0; coefs[cnt] = 1; cnt++;
        if (c1 >= 0) { cols[cnt] = c1; coefs[cnt] = a1; cnt++; }
        if (c2 >= 0) { cols[cnt] = c2; coefs[cnt] = a2; cnt++; }
        if (c3 >= 0) { cols[cnt] = c3; coefs[cnt] = a3; cnt++; }
        record_word_working(cols, coefs, cnt, F5_MAX_W);
        return;
    }
    uint64_t h1 = mix64(r0 * 0x9e3779b97f4a7c15ULL ^ (r1 + 0x517cc1b727220a95ULL));
    __builtin_prefetch(&F5_BLOOM[(h1 & F5_BMASK) >> 6], 0, 0);
    if (*count == F5_PIPE_N) f5_pipe_finish(&pipe[*head]);
    else (*count)++;
    pipe[*head] = (F5Pipe){r0, r1, h1, x0, c1, c2, c3, a1, a2, a3};
    *head = (*head + 1U) & F5_PIPE_MASK;
}

static void *worker_f5_probe(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    F5Pipe pipe[F5_PIPE_N];
    uint32_t head = 0, count = 0;
    size_t work_idx = 0;
    int probe_exact_w = F5_SKIP_LEADER_I ? 6 : 7;
    for (int oi = 0; oi < NUM_ORBITS; oi++) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed) ||
            atomic_load_explicit(&F5_OVERFLOW, memory_order_relaxed)) break;
        int x0 = ORB_START[oi];
        uint64_t x00 = F5_C0[x0][1], x01 = F5_C1[x0][1];
        for (int c1 = x0 + 1; c1 < N_COLS; c1++) {
            if ((work_idx++) % (size_t)a->nthreads != (size_t)a->tid) continue;
            if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed) ||
                atomic_load_explicit(&F5_OVERFLOW, memory_order_relaxed)) break;
            for (int a1 = 1; a1 < 5; a1++) {
                uint64_t s1_0 = swar5_add(x00, F5_C0[c1][a1]);
                uint64_t s1_1 = swar5_add(x01, F5_C1[c1][a1]);
                for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                    for (int a2 = 1; a2 < 5; a2++) {
                        uint64_t s2_0 = swar5_add(s1_0, F5_C0[c2][a2]);
                        uint64_t s2_1 = swar5_add(s1_1, F5_C1[c2][a2]);
                        if (probe_exact_w == 6) {
                            f5_submit(pipe, &head, &count, s2_0, s2_1, x0, c1, c2, -1, (uint8_t)a1, (uint8_t)a2, 0);
                        } else {
                            for (int c3 = c2 + 1; c3 < N_COLS; c3++) {
                                for (int a3 = 1; a3 < 5; a3++) {
                                    uint64_t r0 = swar5_add(s2_0, F5_C0[c3][a3]);
                                    uint64_t r1 = swar5_add(s2_1, F5_C1[c3][a3]);
                                    f5_submit(pipe, &head, &count, r0, r1, x0, c1, c2, c3, (uint8_t)a1, (uint8_t)a2, (uint8_t)a3);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    uint32_t start = (count == F5_PIPE_N) ? head : 0;
    for (uint32_t q = 0; q < count; q++) f5_pipe_finish(&pipe[(start + q) & F5_PIPE_MASK]);
    return NULL;
}

static void f5_check_rhs(uint64_t r0, uint64_t r1, int i, int j, int k, int aj, int ak) {
    if (!canon5_first(&r0, &r1)) return;
    uint64_t h1, h2, h3, h4; f5_hash4(r0, r1, &h1, &h2, &h3, &h4);
    for (size_t slot = (size_t)h1 & F5_HT_MASK; F5_HT[slot].idx != 0xFFFFFFFFU; slot = (slot + 1U) & F5_HT_MASK) {
        if (F5_HT[slot].r0 == r0 && F5_HT[slot].r1 == r1) {
            F5Cand h = F5_CANDS[F5_HT[slot].idx];
            for (int sc = 1; sc < 5; sc++) {
                int cols[7], coefs[7], cnt = 0;
                cols[cnt] = h.x0; coefs[cnt] = 1; cnt++;
                if (h.c1 >= 0) { cols[cnt] = h.c1; coefs[cnt] = h.a1; cnt++; }
                if (h.c2 >= 0) { cols[cnt] = h.c2; coefs[cnt] = h.a2; cnt++; }
                if (h.c3 >= 0) { cols[cnt] = h.c3; coefs[cnt] = h.a3; cnt++; }
                cols[cnt] = i; coefs[cnt] = sc; cnt++;
                if (j >= 0) { cols[cnt] = j; coefs[cnt] = (aj * sc) % 5; cnt++; }
                if (k >= 0) { cols[cnt] = k; coefs[cnt] = (ak * sc) % 5; cnt++; }
                record_word_working(cols, coefs, cnt, F5_MAX_W);
            }
        }
    }
}

static void *worker_f5_verify(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    for (int i = a->tid; i < N_COLS; i += a->nthreads) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
        if (F5_SKIP_LEADER_I && IS_LEADER[i]) continue;
        uint64_t i0 = F5_C0[i][1], i1 = F5_C1[i][1];
        for (int j = i + 1; j < N_COLS; j++) {
            for (int aj = 1; aj < 5; aj++) {
                uint64_t s0 = swar5_add(i0, F5_C0[j][aj]);
                uint64_t s1 = swar5_add(i1, F5_C1[j][aj]);
                for (int k = j + 1; k < N_COLS; k++) {
                    for (int ak = 1; ak < 5; ak++) {
                        uint64_t r0 = swar5_add(s0, F5_C0[k][ak]);
                        uint64_t r1 = swar5_add(s1, F5_C1[k][ak]);
                        f5_check_rhs(r0, r1, i, j, k, aj, ak);
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_orb_f5_stage(int target_w, int nthreads) {
    F5_MAX_W = target_w;
    F5_SKIP_LEADER_I = (target_w == 6) ? 1 : 0;
    unsigned blog = (N_COLS > 350) ? 34U : 28U;
    F5_BMASK = (1ULL << blog) - 1ULL;
    size_t bbytes = (size_t)(1ULL << (blog - 3U));
    void *ptr = NULL;
    if (posix_memalign(&ptr, 2U * 1024U * 1024U, bbytes) != 0) fail_msg(2, "OOM F5 Bloom");
    F5_BLOOM = (uint64_t *)ptr;
#ifdef MADV_HUGEPAGE
    (void)madvise(F5_BLOOM, bbytes, MADV_HUGEPAGE);
#endif
    memset(F5_BLOOM, 0, bbytes);
    F5_CANDS_CAP = 20000000;
    F5_CANDS_N = 0;
    atomic_store_explicit(&F5_OVERFLOW, 0, memory_order_relaxed);
    F5_CANDS = (F5Cand *)malloc(F5_CANDS_CAP * sizeof(F5Cand));
    if (!F5_CANDS) fail_msg(2, "OOM F5_CANDS");

    pthread_t th[16];
    ThrArg args[16];
    for (int t = 0; t < nthreads; t++) args[t] = (ThrArg){t, nthreads};
    spawn_threads(th, nthreads, worker_f5_fill, args, sizeof(ThrArg));
    spawn_threads(th, nthreads, worker_f5_probe, args, sizeof(ThrArg));
    if (atomic_load_explicit(&F5_OVERFLOW, memory_order_relaxed)) fail_msg(5, "F5 candidate buffer overflow (fail closed)");

    if (F5_CANDS_N > 0) {
        if (F5_CANDS_N >= 0xFFFFFFFFULL) fail_msg(5, "F5 candidate count exceeds uint32_t index limit");
        size_t cap = 1024;
        while (cap < F5_CANDS_N * 2U + 64U) cap <<= 1;
        F5_HT = (F5Slot *)malloc(cap * sizeof(F5Slot));
        if (!F5_HT) fail_msg(2, "OOM F5_HT");
        for (size_t i = 0; i < cap; i++) F5_HT[i].idx = 0xFFFFFFFFU;
        F5_HT_MASK = cap - 1U;
        for (size_t i = 0; i < F5_CANDS_N; i++) {
            uint64_t h1, h2, h3, h4; f5_hash4(F5_CANDS[i].r0, F5_CANDS[i].r1, &h1, &h2, &h3, &h4);
            size_t slot = (size_t)h1 & F5_HT_MASK;
            while (F5_HT[slot].idx != 0xFFFFFFFFU) slot = (slot + 1U) & F5_HT_MASK;
            F5_HT[slot] = (F5Slot){F5_CANDS[i].r0, F5_CANDS[i].r1, (uint32_t)i};
        }
        spawn_threads(th, nthreads, worker_f5_verify, args, sizeof(ThrArg));
        free(F5_HT); F5_HT = NULL;
    }
    free(F5_BLOOM); F5_BLOOM = NULL;
    free(F5_CANDS); F5_CANDS = NULL;
}

static void run_orb_f5_w67(int max_w, int nthreads) {
    run_orb_w5(5, nthreads);
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
    run_case2_leaders4_w6(max_w);
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
    run_orb_f5_stage(6, nthreads);
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed) || max_w <= 6) return;
    run_orb_f5_stage(7, nthreads);
}

/* ------------------------------------------------------------------------- */
/* Job parsing, symmetry verification, and main                              */
/* ------------------------------------------------------------------------- */

static void *worker_full_dispatch(void *varg) {
    int max_w = *(int *)varg;
    run_full_no_symmetry(max_w);
    return NULL;
}

static void run_full_threaded(int max_w) {
    pthread_t th;
    spawn_threads(&th, 1, worker_full_dispatch, &max_w, sizeof(int));
}

typedef struct {
    int size;
    int *pts;
} Orbit;

static int cmp_orbit_desc(const void *pa, const void *pb) {
    const Orbit *a = (const Orbit *)pa;
    const Orbit *b = (const Orbit *)pb;
    if (a->size != b->size) return b->size - a->size;
    return a->pts[0] - b->pts[0];
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: %s <job_file> <max_w> [--threads T] [--stop-first] [--check-triorth]\n", argv[0]);
        return 2;
    }
    const char *job_path = argv[1];
    int max_w = atoi(argv[2]);
    if (max_w < 1 || max_w > MAX_W_LIM) fail_msg(2, "max_w must be 1..8");
    int nthreads = 3;
    int do_triorth = 0;
    for (int i = 3; i < argc; i++) {
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--stop-first") == 0) {
            STOP_ON_FIRST = 1;
        } else if (strcmp(argv[i], "--check-triorth") == 0) {
            do_triorth = 1;
        } else {
            fail_msg(2, "unknown CLI flag");
        }
    }
    if (nthreads < 1 || nthreads > 16) fail_msg(2, "threads must be 1..16");

    FILE *f = fopen(job_path, "r");
    if (!f) fail_msg(2, "cannot open job file");
    char kind[16];
    if (fscanf(f, "%15s", kind) != 1) fail_msg(2, "empty job file");

    int *s_cols = NULL;
    int *keep_orig = NULL;
    int *full_to_k = NULL;
    uint8_t *g0_unsorted = NULL;
    uint8_t *g1_unsorted = NULL;

    if (strcmp(kind, "RM") == 0) {
        IS_RM = 1;
        if (fscanf(f, "%d %d %d", &P, &M_DIM, &R_DEG) != 3) fail_msg(2, "bad RM header");
        if (P != 3 && P != 5 && P != 7) fail_msg(2, "unsupported prime p");
        for (int x = 1; x < P; x++) INV_P[x] = modinv(x, P);
        char stag[16];
        if (fscanf(f, "%15s %d", stag, &K_PUNC) != 2 || strcmp(stag, "S") != 0) fail_msg(2, "missing S line");
        uint8_t *H = build_rm_lex(P, M_DIM, R_DEG, &DIM_H, &N_FULL);
        if (N_FULL > MAX_N) fail_msg(2, "N_FULL exceeds MAX_N");
        if (K_PUNC < 1 || K_PUNC >= DIM_H || K_PUNC >= N_FULL) fail_msg(2, "invalid k");
        if (do_triorth) check_triorthogonality(H, DIM_H, N_FULL, P, nthreads);

        s_cols = (int *)malloc((size_t)K_PUNC * sizeof(int));
        uint8_t *in_s = (uint8_t *)calloc((size_t)N_FULL, 1);
        if (!s_cols || !in_s) fail_msg(2, "OOM S");
        for (int i = 0; i < K_PUNC; i++) {
            int c1;
            if (fscanf(f, "%d", &c1) != 1) fail_msg(2, "truncated S list");
            if (c1 < 1 || c1 > N_FULL || in_s[c1 - 1]) fail_msg(2, "invalid or duplicate column in S");
            s_cols[i] = c1 - 1;
            in_s[c1 - 1] = 1;
        }

        /* Forward Gauss-Jordan shortening on columns of S */
        int rk = 0;
        for (int i = 0; i < K_PUNC; i++) {
            int s = s_cols[i];
            int piv = -1;
            for (int r = rk; r < DIM_H; r++) {
                if (H[(size_t)r * (size_t)N_FULL + (size_t)s] != 0) { piv = r; break; }
            }
            if (piv < 0) fail_msg(4, "puncture set S is rank-deficient");
            if (piv != rk) {
                for (int j = 0; j < N_FULL; j++) {
                    uint8_t tmp = H[(size_t)rk * (size_t)N_FULL + (size_t)j];
                    H[(size_t)rk * (size_t)N_FULL + (size_t)j] = H[(size_t)piv * (size_t)N_FULL + (size_t)j];
                    H[(size_t)piv * (size_t)N_FULL + (size_t)j] = tmp;
                }
            }
            int sc = INV_P[H[(size_t)rk * (size_t)N_FULL + (size_t)s]];
            if (sc != 1) {
                for (int j = 0; j < N_FULL; j++) {
                    H[(size_t)rk * (size_t)N_FULL + (size_t)j] =
                        (uint8_t)((H[(size_t)rk * (size_t)N_FULL + (size_t)j] * sc) % P);
                }
            }
            const uint8_t *rp = H + (size_t)rk * (size_t)N_FULL;
            for (int r = 0; r < DIM_H; r++) {
                if (r == rk) continue;
                int fv = H[(size_t)r * (size_t)N_FULL + (size_t)s];
                if (!fv) continue;
                int mf = P - fv;
                uint8_t *rr = H + (size_t)r * (size_t)N_FULL;
                for (int j = 0; j < N_FULL; j++) {
                    rr[j] = (uint8_t)((rr[j] + mf * rp[j]) % P);
                }
            }
            rk++;
        }

        RHO = DIM_H - K_PUNC;
        N_COLS = N_FULL - K_PUNC;
        if (RHO > MAX_RHO) fail_msg(2, "rho exceeds MAX_RHO");

        keep_orig = (int *)malloc((size_t)N_COLS * sizeof(int));
        full_to_k = (int *)malloc((size_t)N_FULL * sizeof(int));
        if (!keep_orig || !full_to_k) fail_msg(2, "OOM keep");
        int ki = 0;
        for (int c = 0; c < N_FULL; c++) {
            if (!in_s[c]) {
                keep_orig[ki] = c;
                ORIG_LABEL[ki] = c + 1;
                full_to_k[c] = ki;
                ki++;
            } else {
                full_to_k[c] = -1;
            }
        }
        free(in_s);

        g1_unsorted = (uint8_t *)malloc((size_t)K_PUNC * (size_t)N_COLS);
        g0_unsorted = (uint8_t *)malloc((size_t)RHO * (size_t)N_COLS);
        if (!g1_unsorted || !g0_unsorted) fail_msg(2, "OOM G0/G1");
        for (int r = 0; r < K_PUNC; r++) {
            for (int c = 0; c < N_COLS; c++) {
                g1_unsorted[(size_t)r * (size_t)N_COLS + (size_t)c] = H[(size_t)r * (size_t)N_FULL + (size_t)keep_orig[c]];
            }
        }
        for (int r = 0; r < RHO; r++) {
            for (int c = 0; c < N_COLS; c++) {
                g0_unsorted[(size_t)r * (size_t)N_COLS + (size_t)c] = H[(size_t)(K_PUNC + r) * (size_t)N_FULL + (size_t)keep_orig[c]];
            }
        }
        free(H);
        printf("input rm p=%d m=%d r=%d N=%d dim=%d k=%d n=%d rho=%d\n",
               P, M_DIM, R_DEG, N_FULL, DIM_H, K_PUNC, N_COLS, RHO);
    } else if (strcmp(kind, "MAT") == 0) {
        IS_RM = 0;
        if (fscanf(f, "%d %d %d", &P, &RHO, &N_COLS) != 3) fail_msg(2, "bad MAT header");
        if (P != 3 && P != 5 && P != 7) fail_msg(2, "unsupported prime p");
        if (RHO < 1 || RHO > MAX_RHO || N_COLS < 1 || N_COLS > MAX_N) fail_msg(2, "bad MAT dims");
        for (int x = 1; x < P; x++) INV_P[x] = modinv(x, P);
        N_FULL = N_COLS;
        g0_unsorted = (uint8_t *)malloc((size_t)RHO * (size_t)N_COLS);
        if (!g0_unsorted) fail_msg(2, "OOM MAT");
        for (int r = 0; r < RHO; r++) {
            for (int c = 0; c < N_COLS; c++) {
                int v;
                if (fscanf(f, "%d", &v) != 1) fail_msg(2, "truncated MAT");
                v %= P; if (v < 0) v += P;
                g0_unsorted[(size_t)r * (size_t)N_COLS + (size_t)c] = (uint8_t)v;
            }
        }
        for (int c = 0; c < N_COLS; c++) ORIG_LABEL[c] = c + 1;
        printf("input mat p=%d rho=%d n=%d\n", P, RHO, N_COLS);
    } else {
        fail_msg(2, "job must start with RM or MAT");
    }

    /* Optional G symmetry block */
    int *perm_ord = (int *)malloc((size_t)N_COLS * sizeof(int));
    if (!perm_ord) fail_msg(2, "OOM perm_ord");
    for (int c = 0; c < N_COLS; c++) perm_ord[c] = c;

    char gtag[16];
    if (fscanf(f, "%15s", gtag) == 1) {
        if (strcmp(gtag, "G") != 0) fail_msg(2, "unexpected trailing token (expected G)");
        if (fscanf(f, "%d", &NUM_GENS) != 1 || NUM_GENS < 1 || NUM_GENS > 64) fail_msg(2, "bad G count");

        /* Compute forward RREF of g0_unsorted for direct rowspace invariance check */
        uint8_t *g0_rref = (uint8_t *)malloc((size_t)RHO * (size_t)N_COLS);
        int piv_cols[MAX_RHO];
        if (!g0_rref) fail_msg(2, "OOM g0_rref");
        memcpy(g0_rref, g0_unsorted, (size_t)RHO * (size_t)N_COLS);
        int rk_g0 = rref_forward(g0_rref, RHO, N_COLS, P, piv_cols);
        if (IS_RM && rk_g0 != RHO) fail_msg(4, "G0 is rank-deficient");

        int **gen_perms_k = (int **)malloc((size_t)NUM_GENS * sizeof(int *));
        if (!gen_perms_k) fail_msg(2, "OOM gen_perms_k");

        for (int g = 0; g < NUM_GENS; g++) {
            char gtype[16];
            if (fscanf(f, "%15s", gtype) != 1) fail_msg(2, "truncated G generator");
            int *full_perm = (int *)malloc((size_t)N_FULL * sizeof(int));
            uint8_t *seen = (uint8_t *)calloc((size_t)N_FULL, 1);
            if (!full_perm || !seen) fail_msg(2, "OOM full_perm");

            if (strcmp(gtype, "AFF") == 0) {
                if (!IS_RM) fail_msg(2, "AFF generator only valid in RM mode");
                int A[16][16], b[16];
                for (int i = 0; i < M_DIM; i++) {
                    for (int j = 0; j < M_DIM; j++) {
                        if (fscanf(f, "%d", &A[i][j]) != 1) fail_msg(2, "truncated AFF matrix");
                        A[i][j] %= P; if (A[i][j] < 0) A[i][j] += P;
                    }
                }
                for (int i = 0; i < M_DIM; i++) {
                    if (fscanf(f, "%d", &b[i]) != 1) fail_msg(2, "truncated AFF shift");
                    b[i] %= P; if (b[i] < 0) b[i] += P;
                }
                int pows[16];
                pows[0] = 1;
                for (int i = 1; i < M_DIM; i++) pows[i] = pows[i - 1] * P;
                for (int xidx = 0; xidx < N_FULL; xidx++) {
                    int xv[16], tmp = xidx;
                    for (int i = 0; i < M_DIM; i++) { xv[i] = tmp % P; tmp /= P; }
                    int yidx = 0;
                    for (int i = 0; i < M_DIM; i++) {
                        int s = b[i];
                        for (int j = 0; j < M_DIM; j++) s += A[i][j] * xv[j];
                        yidx += (s % P) * pows[i];
                    }
                    full_perm[xidx] = yidx;
                }
            } else if (strcmp(gtype, "PERM") == 0) {
                for (int i = 0; i < N_FULL; i++) {
                    int v;
                    if (fscanf(f, "%d", &v) != 1) fail_msg(2, "truncated PERM");
                    if (v < 0 || v >= N_FULL) fail_msg(4, "PERM entry out of range");
                    full_perm[i] = v;
                }
            } else {
                fail_msg(2, "generator type must be AFF or PERM");
            }

            /* Bijection check */
            for (int i = 0; i < N_FULL; i++) {
                int y = full_perm[i];
                if (y < 0 || y >= N_FULL || seen[y]) fail_msg(4, "generator is not a bijection");
                seen[y] = 1;
            }
            free(seen);

            /* S -> S and K -> K check */
            int *pk = (int *)malloc((size_t)N_COLS * sizeof(int));
            if (!pk) fail_msg(2, "OOM pk");
            if (IS_RM) {
                for (int i = 0; i < K_PUNC; i++) {
                    int y = full_perm[s_cols[i]];
                    if (full_to_k[y] != -1) fail_msg(4, "generator does NOT map S -> S");
                }
                for (int c = 0; c < N_COLS; c++) {
                    int y = full_perm[keep_orig[c]];
                    if (full_to_k[y] < 0) fail_msg(4, "generator does NOT map K -> K");
                    pk[c] = full_to_k[y];
                }
            } else {
                for (int c = 0; c < N_COLS; c++) pk[c] = full_perm[c];
            }
            free(full_perm);

            /* Direct rowspace invariance check on G0! */
            verify_rowspace_invariance(g0_unsorted, g0_rref, piv_cols, rk_g0, RHO, N_COLS, P, pk, g);
            gen_perms_k[g] = pk;
        }
        free(g0_rref);

        /* Compute G-orbits on K by BFS and verify complete disjoint coverage */
        uint8_t *vis = (uint8_t *)calloc((size_t)N_COLS, 1);
        int *queue = (int *)malloc((size_t)N_COLS * sizeof(int));
        Orbit *orbs = (Orbit *)malloc((size_t)N_COLS * sizeof(Orbit));
        if (!vis || !queue || !orbs) fail_msg(2, "OOM orbits");
        int norb = 0;
        int total_cov = 0;
        for (int s = 0; s < N_COLS; s++) {
            if (vis[s]) continue;
            int qh = 0, qt = 0;
            queue[qt++] = s;
            vis[s] = 1;
            while (qh < qt) {
                int u = queue[qh++];
                for (int g = 0; g < NUM_GENS; g++) {
                    int v = gen_perms_k[g][u];
                    if (!vis[v]) {
                        vis[v] = 1;
                        queue[qt++] = v;
                    }
                }
            }
            orbs[norb].size = qt;
            orbs[norb].pts = (int *)malloc((size_t)qt * sizeof(int));
            if (!orbs[norb].pts) fail_msg(2, "OOM orb pts");
            memcpy(orbs[norb].pts, queue, (size_t)qt * sizeof(int));
            /* Sort points inside orbit ascending */
            for (int a = 1; a < qt; a++) {
                int tv = orbs[norb].pts[a], j = a - 1;
                while (j >= 0 && orbs[norb].pts[j] > tv) {
                    orbs[norb].pts[j + 1] = orbs[norb].pts[j];
                    j--;
                }
                orbs[norb].pts[j + 1] = tv;
            }
            total_cov += qt;
            norb++;
        }
        if (total_cov != N_COLS) fail_msg(4, "orbit partition failed coverage check");
        qsort(orbs, (size_t)norb, sizeof(Orbit), cmp_orbit_desc);

        NUM_ORBITS = norb;
        memset(IS_LEADER, 0, sizeof(IS_LEADER));
        int cur = 0;
        for (int oi = 0; oi < norb; oi++) {
            ORB_START[oi] = cur;
            ORB_SIZE[oi] = orbs[oi].size;
            IS_LEADER[cur] = 1;
            for (int t = 0; t < orbs[oi].size; t++) {
                perm_ord[cur++] = orbs[oi].pts[t];
            }
            free(orbs[oi].pts);
        }
        free(orbs); free(vis); free(queue);
        for (int g = 0; g < NUM_GENS; g++) free(gen_perms_k[g]);
        free(gen_perms_k);
        printf("GROUP gens=%d orbits=%d covered=%d\n", NUM_GENS, NUM_ORBITS, cur);
    }
    fclose(f);

    /* Reorder G0 (and G1) into working orbit order and convert G0 to forward RREF */
    G0_RAW = (uint8_t *)malloc((size_t)RHO * (size_t)N_COLS);
    if (!G0_RAW) fail_msg(2, "OOM G0_RAW");
    for (int r = 0; r < RHO; r++) {
        for (int c = 0; c < N_COLS; c++) {
            G0_RAW[(size_t)r * (size_t)N_COLS + (size_t)c] = g0_unsorted[(size_t)r * (size_t)N_COLS + (size_t)perm_ord[c]];
        }
    }
    if (IS_RM && g1_unsorted) {
        G1_RAW = (uint8_t *)malloc((size_t)K_PUNC * (size_t)N_COLS);
        if (!G1_RAW) fail_msg(2, "OOM G1_RAW");
        for (int r = 0; r < K_PUNC; r++) {
            for (int c = 0; c < N_COLS; c++) {
                G1_RAW[(size_t)r * (size_t)N_COLS + (size_t)c] = g1_unsorted[(size_t)r * (size_t)N_COLS + (size_t)perm_ord[c]];
            }
        }
    }
    for (int c = 0; c < N_COLS; c++) COL_LABEL[c] = ORIG_LABEL[perm_ord[c]];
    free(g0_unsorted); free(g1_unsorted); free(perm_ord);
    free(s_cols); free(keep_orig); free(full_to_k);

    /* Build fast column representations */
    NW = (RHO + 7) / 8;
    REP_128_MINUS_P = (uint64_t)(128 - P) * 0x0101010101010101ULL;
    COL_SWAR = (uint64_t *)calloc((size_t)N_COLS * (size_t)P * (size_t)NW, sizeof(uint64_t));
    if (!COL_SWAR) fail_msg(2, "OOM COL_SWAR");
    for (int r = 0; r < RHO; r++) {
        for (int c = 0; c < N_COLS; c++) {
            int val = G0_RAW[(size_t)r * (size_t)N_COLS + (size_t)c];
            for (int a = 1; a < P; a++) {
                uint64_t d = (uint64_t)((val * a) % P);
                COL_SWAR[((size_t)c * (size_t)P + (size_t)a) * (size_t)NW + (size_t)(r / 8)] |=
                    d << ((unsigned)(r % 8) * 8U);
            }
            if (P == 3) {
                if (val == 1) {
                    if (r < 64) F3_B0_0[c] |= 1ULL << (unsigned)r;
                    else F3_B0_1[c] |= 1ULL << (unsigned)(r - 64);
                } else if (val == 2) {
                    if (r < 64) F3_B1_0[c] |= 1ULL << (unsigned)r;
                    else F3_B1_1[c] |= 1ULL << (unsigned)(r - 64);
                }
            } else if (P == 5 && RHO <= 32) {
                for (int a = 1; a < 5; a++) {
                    uint64_t d = (uint64_t)((val * a) % 5);
                    if (r < 16) F5_C0[c][a] |= d << ((unsigned)r * 4U);
                    else F5_C1[c][a] |= d << ((unsigned)(r - 16) * 4U);
                }
            }
        }
    }

    /* Dispatch exact MITM */
    if (NUM_GENS == 0) {
        run_full_threaded(max_w);
    } else {
        if (max_w <= 5) {
            run_orb_w5(max_w, nthreads);
        } else if (max_w == 6 && P == 3) {
            run_orb_f3_w6(nthreads);
        } else if ((max_w == 6 || max_w == 7) && P == 5 && RHO <= 32) {
            run_orb_f5_w67(max_w, nthreads);
        } else {
            run_full_threaded(max_w);
        }
    }

    if (atomic_load_explicit(&WORDS_OVERFLOW, memory_order_relaxed)) {
        fail_msg(5, "word storage buffer overflow (fail closed)");
    }

    /* Deduplicate and sort WORDS */
    if (WORDS_N > 1) qsort(WORDS, WORDS_N, sizeof(Word), cmp_word);
    size_t uniq = 0;
    for (size_t i = 0; i < WORDS_N; i++) {
        if (uniq == 0 || cmp_word(&WORDS[i], &WORDS[uniq - 1]) != 0) {
            WORDS[uniq++] = WORDS[i];
        }
    }
    WORDS_N = uniq;

    uint64_t counts[MAX_W_LIM + 1] = {0};
    int min_w_found = 0;
    for (size_t i = 0; i < WORDS_N; i++) {
        counts[WORDS[i].wt] += (uint64_t)(P - 1);
        if (min_w_found == 0 || WORDS[i].wt < min_w_found) min_w_found = WORDS[i].wt;
    }

    if (NUM_GENS == 0) {
        for (int w = 1; w <= max_w; w++) {
            printf("A %d %" PRIu64 "\n", w, counts[w]);
        }
    } else {
        printf("ORBIT_CERT max_w=%d orbits=%d found_canonical=%zu zero_below_or_eq=%d min_w_found=%d\n",
               max_w, NUM_ORBITS, WORDS_N, (WORDS_N == 0) ? 1 : 0, min_w_found);
    }
    for (size_t i = 0; i < WORDS_N; i++) {
        printf("W %d", WORDS[i].wt);
        for (int j = 0; j < WORDS[i].wt; j++) {
            printf(" %d:%d", WORDS[i].cols[j], WORDS[i].coefs[j]);
        }
        if (IS_RM) printf(" logical_nz=%d", WORDS[i].logical_nz);
        printf("\n");
    }
    printf("RESULT ok\n");
    fflush(stdout);

    free(G0_RAW); free(G1_RAW); free(COL_SWAR); free(WORDS);
    return 0;
}
