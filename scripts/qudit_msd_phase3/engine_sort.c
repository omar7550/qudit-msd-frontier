/* Engine 2 (Radix-Sorted Exact Base-p Key MITM — ZERO hash tables, ZERO Bloom filters)
 * for exact certification of punctured Reed-Muller triorthogonal codes over F_p (p in {3, 5, 7}),
 * with optional AGL(m, p) orbit-reduction.
 *
 * Independently written from engine_hash.c with distinct algorithms throughout:
 *   - Monomial generation: reverse-degree, reverse-lexicographic order.
 *   - Shortening: augmented [H_S | I] forward-pivot row-transform elimination followed by multiplying
 *     by H_K to form G1 and G0, then backward-pivot RREF on G0 (distinct row basis).
 *   - Group invariance check: verifies every generator is a bijection on 0..N-1 (or 0..n-1),
 *     maps S -> S and K -> K, preserves rowspace(G0) directly via a separate backward-pivot RREF
 *     reduction of G0 * P_g, and computes G-orbits via iterative DFS with complete coverage check.
 *   - Normalization: scales vectors by the inverse of their LAST nonzero entry.
 *   - Matching: exact base-p 64-bit integer keys (3^40 < 2^64, 5^27 < 2^64, 7^22 < 2^64)
 *     sorted via radix/bucket sort + directory binary search (zero hash tables, zero Bloom filters).
 *   - Every reported codeword is reconstructed in original 1-indexed labels and re-verified
 *     digit-by-digit against raw G0 (and G1 in RM mode).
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
_Static_assert(MAX_N <= 8192, "MAX_N exceeds 13-bit PairRec column index");

static int IS_RM = 0;
static int P = 0, M_DIM = 0, R_DEG = 0;
static int N_FULL = 0, DIM_H = 0, K_PUNC = 0;
static int RHO = 0, N_COLS = 0;
static int INV_P[8];
static int K_PACK = 0; /* number of trailing rows packed into exact 64-bit base-p integer */
static uint64_t POW_P[48];

static int ORIG_LABEL[MAX_N];
static int COL_LABEL[MAX_N];
static int NUM_GENS = 0;
static int NUM_ORBITS = 0;
static int ORB_START[MAX_N];
static int ORB_SIZE[MAX_N];

/* Raw G0 (RHO x N_COLS) and G1 (K_PUNC x N_COLS) in working column order */
static uint8_t *G0_RAW = NULL;
static uint8_t *G1_RAW = NULL;
/* Column-major byte layout: COL_BYTE[c * RHO + r] (distinct from engine_hash's SWAR layout) */
static uint8_t *COL_BYTE = NULL;

/* Specialized column tables for high-weight orbit-reduced exact-key radix sort */
static uint64_t F3_B0_0[MAX_N], F3_B1_0[MAX_N], F3_B0_1[MAX_N], F3_B1_1[MAX_N];
static uint64_t F5_C0[MAX_N][5], F5_C1[MAX_N][5];

/* Precomputed exact base-3 / base-5 lookup tables for fast exact-key extraction */
static uint64_t F3_PACK4[16][16]; /* 4-trit table: 16x16 = 256 entries */
static uint64_t F5_PACK4[65536]; /* 4 nibbles (4 base-5 digits) -> exact integer 0..624 */

static int modinv(int a, int p) {
    a %= p;
    if (a < 0) a += p;
    for (int x = 1; x < p; x++) {
        if ((a * x) % p == 1) return x;
    }
    return 0;
}

static void fail_msg(int code, const char *msg) {
    fprintf(stderr, "engine_sort error: %s\n", msg);
    exit(code);
}

static void spawn_threads(pthread_t *th, int nthreads, void *(*fn)(void *), void *args, size_t arg_stride) {
    for (int t = 0; t < nthreads; t++) {
        int rc = pthread_create(&th[t], NULL, fn, (char *)args + (size_t)t * arg_stride);
        if (rc != 0) {
            fprintf(stderr, "engine_sort fatal: pthread_create failed (rc=%d, errno=%d)\n", rc, errno);
            fflush(stderr);
            _exit(3);
        }
    }
    for (int t = 0; t < nthreads; t++) {
        int rc = pthread_join(th[t], NULL);
        if (rc != 0) {
            fprintf(stderr, "engine_sort fatal: pthread_join failed (rc=%d)\n", rc);
            fflush(stderr);
            _exit(3);
        }
    }
}

static void init_pack_tables(void) {
    if (P == 3) K_PACK = (RHO < 40) ? RHO : 40;
    else if (P == 5) K_PACK = (RHO < 27) ? RHO : 27;
    else K_PACK = (RHO < 22) ? RHO : 22;

    POW_P[0] = 1ULL;
    for (int i = 1; i <= K_PACK; i++) POW_P[i] = POW_P[i - 1] * (uint64_t)P;

    /* 4-trit exact base-3 table */
    for (int b0 = 0; b0 < 16; b0++) {
        for (int b1 = 0; b1 < 16; b1++) {
            uint64_t v = 0, pw = 1;
            for (int k = 0; k < 4; k++) {
                int d = ((b0 >> k) & 1) ? 1 : (((b1 >> k) & 1) ? 2 : 0);
                v += (uint64_t)d * pw;
                pw *= 3ULL;
            }
            F3_PACK4[b0][b1] = v;
        }
    }
    /* 4-nibble exact base-5 table */
    for (uint32_t mask = 0; mask < 65536U; mask++) {
        uint64_t d0 = mask & 0xFU;
        uint64_t d1 = (mask >> 4) & 0xFU;
        uint64_t d2 = (mask >> 8) & 0xFU;
        uint64_t d3 = (mask >> 12) & 0xFU;
        if (d0 < 5 && d1 < 5 && d2 < 5 && d3 < 5) {
            F5_PACK4[mask] = d0 + 5ULL * d1 + 25ULL * d2 + 125ULL * d3;
        } else {
            F5_PACK4[mask] = 0;
        }
    }
}

/* ------------------------------------------------------------------------- */
/* Reverse-degree RM builder, left-kernel shortening, backward-pivot RREF    */
/* ------------------------------------------------------------------------- */

static int count_monomials(int p, int m, int r) {
    int exp_v[16] = {0}, cnt = 0;
    for (;;) {
        int s = 0;
        for (int i = 0; i < m; i++) s += exp_v[i];
        if (s <= r) cnt++;
        int pos = m - 1;
        while (pos >= 0 && exp_v[pos] == p - 1) { exp_v[pos] = 0; pos--; }
        if (pos < 0) break;
        exp_v[pos]++;
    }
    return cnt;
}

/* Generate RM_p(r, m) in REVERSE degree (r down to 0) and reverse-lex order */
static uint8_t *build_rm_revdeg(int p, int m, int r, int *out_dim, int *out_n) {
    if (m < 1 || m > 12 || r < 0 || r > m * (p - 1)) fail_msg(2, "invalid RM parameters");
    int n = 1;
    for (int i = 0; i < m; i++) {
        if (n > MAX_N / p) fail_msg(2, "N_FULL exceeds MAX_N");
        n *= p;
    }
    int dim = count_monomials(p, m, r);
    uint8_t *H = (uint8_t *)malloc((size_t)dim * (size_t)n);
    uint8_t *X = (uint8_t *)malloc((size_t)n * (size_t)m);
    if (!H || !X) fail_msg(2, "OOM RM revdeg");

    for (int c = 0; c < n; c++) {
        int tmp = c;
        for (int i = 0; i < m; i++) {
            X[(size_t)c * (size_t)m + (size_t)i] = (uint8_t)(tmp % p);
            tmp /= p;
        }
    }

    int row = 0;
    for (int deg = r; deg >= 0; deg--) {
        int exp_v[16];
        for (int i = 0; i < m; i++) exp_v[i] = p - 1;
        for (;;) {
            int s = 0;
            for (int i = 0; i < m; i++) s += exp_v[i];
            if (s == deg) {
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
            while (pos >= 0 && exp_v[pos] == 0) { exp_v[pos] = p - 1; pos--; }
            if (pos < 0) break;
            exp_v[pos]--;
        }
    }
    free(X);
    if (row != dim) fail_msg(2, "monomial count mismatch");
    *out_dim = dim;
    *out_n = n;
    return H;
}

/* Independent triorthogonality check (descending outer index c, then b, then a) */
typedef struct {
    int tid, nthreads;
    const uint8_t *H;
    int dim, n, p;
    uint64_t bad_pairs;
    uint64_t bad_triples;
} TriArg;

static void *worker_triorth(void *varg) {
    TriArg *ta = (TriArg *)varg;
    int dim = ta->dim, n = ta->n, p = ta->p;
    uint64_t bp = 0, bt = 0;
    uint8_t *bc = (uint8_t *)malloc((size_t)n);
    if (!bc) _exit(2);
    for (int c = dim - 1 - ta->tid; c >= 0; c -= ta->nthreads) {
        const uint8_t *hc = ta->H + (size_t)c * (size_t)n;
        for (int b = c; b >= 0; b--) {
            const uint8_t *hb = ta->H + (size_t)b * (size_t)n;
            uint64_t ps = 0;
            for (int i = 0; i < n; i++) {
                uint8_t prod = (uint8_t)((hc[i] * hb[i]) % p);
                bc[i] = prod;
                ps += prod;
            }
            if (ps % (uint64_t)p != 0) bp++;
            for (int a = b; a >= 0; a--) {
                const uint8_t *ha = ta->H + (size_t)a * (size_t)n;
                uint64_t ts = 0;
                for (int i = 0; i < n; i++) ts += (uint64_t)bc[i] * (uint64_t)ha[i];
                if (ts % (uint64_t)p != 0) bt++;
            }
        }
    }
    free(bc);
    ta->bad_pairs = bp;
    ta->bad_triples = bt;
    return NULL;
}

static void check_triorthogonality(const uint8_t *H, int dim, int n, int p, int nthreads) {
    pthread_t th[16];
    TriArg args[16];
    for (int t = 0; t < nthreads; t++) args[t] = (TriArg){t, nthreads, H, dim, n, p, 0, 0};
    spawn_threads(th, nthreads, worker_triorth, args, sizeof(TriArg));
    uint64_t bp = 0, bt = 0;
    for (int t = 0; t < nthreads; t++) {
        bp += args[t].bad_pairs;
        bt += args[t].bad_triples;
    }
    uint64_t pairs = (uint64_t)dim * (uint64_t)(dim + 1) / 2ULL;
    uint64_t triples = (uint64_t)dim * (uint64_t)(dim + 1) * (uint64_t)(dim + 2) / 6ULL;
    printf("TRIORTH pairs=%" PRIu64 " triples=%" PRIu64 " bad_pairs=%" PRIu64 " bad_triples=%" PRIu64 "\n",
           pairs, triples, bp, bt);
    if (bp != 0 || bt != 0) fail_msg(4, "ambient RM space failed triorthogonality");
}

/* Backward-pivot RREF: pivots selected from column cols-1 down to 0 */
static int rref_backward(uint8_t *M, int rows, int cols, int p, int *piv_cols) {
    int rk = 0;
    for (int c = cols - 1; c >= 0 && rk < rows; c--) {
        int piv = -1;
        for (int r = rk; r < rows; r++) {
            if (M[(size_t)r * (size_t)cols + (size_t)c] != 0) { piv = r; break; }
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
            for (int j = 0; j < cols; j++) {
                M[(size_t)rk * (size_t)cols + (size_t)j] =
                    (uint8_t)((M[(size_t)rk * (size_t)cols + (size_t)j] * sc) % p);
            }
        }
        const uint8_t *rp = M + (size_t)rk * (size_t)cols;
        for (int r = 0; r < rows; r++) {
            if (r == rk) continue;
            int fv = M[(size_t)r * (size_t)cols + (size_t)c];
            if (!fv) continue;
            int mf = p - fv;
            uint8_t *rr = M + (size_t)r * (size_t)cols;
            for (int j = 0; j < cols; j++) {
                rr[j] = (uint8_t)((rr[j] + mf * rp[j]) % p);
            }
        }
        if (piv_cols) piv_cols[rk] = c;
        rk++;
    }
    return rk;
}

/* Augmented [H_S | I] row-transform shortening: eliminates [H_S | I_dim] by forward row pivots
 * and multiplies the resulting transform by H_K to produce G1 (k x n) and G0 (rho x n) without modifying H. */
static void shorten_left_kernel(const uint8_t *H, int dim, int n_full, const int *s_cols, int k,
                                const int *keep_orig, int n_keep, int p,
                                uint8_t *G1_out, uint8_t *G0_out) {
    /* Build augmented matrix [H_S | I_dim] of size dim x (k + dim) */
    int w = k + dim;
    uint8_t *Aug = (uint8_t *)calloc((size_t)dim * (size_t)w, 1);
    if (!Aug) fail_msg(2, "OOM Aug");
    for (int r = 0; r < dim; r++) {
        for (int j = 0; j < k; j++) {
            Aug[(size_t)r * (size_t)w + (size_t)j] = H[(size_t)r * (size_t)n_full + (size_t)s_cols[j]];
        }
        Aug[(size_t)r * (size_t)w + (size_t)(k + r)] = 1;
    }

    int rk = 0;
    for (int j = 0; j < k; j++) {
        int piv = -1;
        for (int r = rk; r < dim; r++) {
            if (Aug[(size_t)r * (size_t)w + (size_t)j] != 0) { piv = r; break; }
        }
        if (piv < 0) { free(Aug); fail_msg(4, "puncture set S is rank-deficient (left-kernel)"); }
        if (piv != rk) {
            for (int c = 0; c < w; c++) {
                uint8_t t = Aug[(size_t)rk * (size_t)w + (size_t)c];
                Aug[(size_t)rk * (size_t)w + (size_t)c] = Aug[(size_t)piv * (size_t)w + (size_t)c];
                Aug[(size_t)piv * (size_t)w + (size_t)c] = t;
            }
        }
        int sc = INV_P[Aug[(size_t)rk * (size_t)w + (size_t)j]];
        if (sc != 1) {
            for (int c = 0; c < w; c++) {
                Aug[(size_t)rk * (size_t)w + (size_t)c] =
                    (uint8_t)((Aug[(size_t)rk * (size_t)w + (size_t)c] * sc) % p);
            }
        }
        const uint8_t *rp = Aug + (size_t)rk * (size_t)w;
        for (int r = 0; r < dim; r++) {
            if (r == rk) continue;
            int fv = Aug[(size_t)r * (size_t)w + (size_t)j];
            if (!fv) continue;
            int mf = p - fv;
            uint8_t *rr = Aug + (size_t)r * (size_t)w;
            for (int c = 0; c < w; c++) rr[c] = (uint8_t)((rr[c] + mf * rp[c]) % p);
        }
        rk++;
    }

    /* Extract H_keep (dim x n_keep) and multiply Transform (dim x dim) * H_keep */
    uint8_t *Hk = (uint8_t *)malloc((size_t)dim * (size_t)n_keep);
    if (!Hk) fail_msg(2, "OOM Hk");
    for (int r = 0; r < dim; r++) {
        for (int c = 0; c < n_keep; c++) {
            Hk[(size_t)r * (size_t)n_keep + (size_t)c] = H[(size_t)r * (size_t)n_full + (size_t)keep_orig[c]];
        }
    }
    for (int r = 0; r < k; r++) {
        uint8_t *dst = G1_out + (size_t)r * (size_t)n_keep;
        memset(dst, 0, (size_t)n_keep);
        const uint8_t *tr = Aug + (size_t)r * (size_t)w + k;
        for (int u = 0; u < dim; u++) {
            int coef = tr[u];
            if (!coef) continue;
            const uint8_t *hu = Hk + (size_t)u * (size_t)n_keep;
            for (int c = 0; c < n_keep; c++) dst[c] = (uint8_t)((dst[c] + coef * hu[c]) % p);
        }
    }
    int rho = dim - k;
    for (int r = 0; r < rho; r++) {
        uint8_t *dst = G0_out + (size_t)r * (size_t)n_keep;
        memset(dst, 0, (size_t)n_keep);
        const uint8_t *tr = Aug + (size_t)(k + r) * (size_t)w + k;
        for (int u = 0; u < dim; u++) {
            int coef = tr[u];
            if (!coef) continue;
            const uint8_t *hu = Hk + (size_t)u * (size_t)n_keep;
            for (int c = 0; c < n_keep; c++) dst[c] = (uint8_t)((dst[c] + coef * hu[c]) % p);
        }
    }
    free(Hk);
    free(Aug);
}

/* Verify every row of G0 * P_g reduces to 0 against backward-pivot RREF of G0 */
static void verify_rowspace_invariance_bwd(const uint8_t *g0_orig, const uint8_t *g0_bwd,
                                           const int *piv_cols, int rk, int rho, int n, int p,
                                           const int *perm_k, int gen_idx) {
    uint8_t *row_buf = (uint8_t *)malloc((size_t)n);
    if (!row_buf) fail_msg(2, "OOM rowspace check");
    for (int r = 0; r < rho; r++) {
        const uint8_t *src = g0_orig + (size_t)r * (size_t)n;
        for (int c = 0; c < n; c++) row_buf[perm_k[c]] = src[c];
        for (int pr = 0; pr < rk; pr++) {
            int pc = piv_cols[pr];
            int f = row_buf[pc];
            if (!f) continue;
            int mf = p - f;
            const uint8_t *rr = g0_bwd + (size_t)pr * (size_t)n;
            for (int j = 0; j < n; j++) row_buf[j] = (uint8_t)((row_buf[j] + mf * rr[j]) % p);
        }
        for (int c = 0; c < n; c++) {
            if (row_buf[c] != 0) {
                free(row_buf);
                fprintf(stderr, "engine_sort error: generator %d fails rowspace(G0) invariance (row %d, col %d)\n",
                        gen_idx, r, c);
                exit(4);
            }
        }
    }
    free(row_buf);
}

/* ------------------------------------------------------------------------- */
/* Canonical codeword storage & exact digit-by-digit verification            */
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

static int record_word_working(const int *wcols, const int *wcoefs, int cnt, int max_w) {
    int ucol[16], uval[16], u = 0;
    for (int i = 0; i < cnt; i++) {
        int c = wcols[i];
        int a = wcoefs[i] % P;
        if (a < 0) a += P;
        if (!a) continue;
        int found = -1;
        for (int j = 0; j < u; j++) {
            if (ucol[j] == c) { found = j; break; }
        }
        if (found >= 0) uval[found] = (uval[found] + a) % P;
        else { ucol[u] = c; uval[u] = a; u++; }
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
        Word *nb = (Word *)realloc(WORDS, ncap * sizeof(Word));
        if (!nb) { pthread_mutex_unlock(&WORD_LOCK); fail_msg(2, "OOM WORDS"); }
        WORDS = nb;
        WORDS_CAP = ncap;
    }
    WORDS[WORDS_N++] = w;
    if (STOP_ON_FIRST) atomic_store_explicit(&STOP_FLAG, 1, memory_order_relaxed);
    pthread_mutex_unlock(&WORD_LOCK);
    return wt;
}

/* ------------------------------------------------------------------------- */
/* LAST-nonzero-entry canonicalization & exact base-p 64-bit integer keys    */
/* ------------------------------------------------------------------------- */

/* Normalize byte vector v[0..RHO-1] by its LAST nonzero entry, return 1 if nonzero, 0 if zero.
 * Outputs exact base-p integer key of the last K_PACK entries (start = RHO - K_PACK):
 * sum_{t=0}^{K_PACK-1} v_norm[start + t] * P^t (most significant digit at r = RHO - 1). */
static inline int byte_canon_last_key(const uint8_t *v, uint64_t *out_key) {
    int last_nz = -1;
    for (int r = RHO - 1; r >= 0; r--) {
        if (v[r] != 0) { last_nz = r; break; }
    }
    if (last_nz < 0) return 0;
    int sc = INV_P[v[last_nz]];
    uint64_t key = 0;
    int start = RHO - K_PACK;
    if (start < 0) start = 0;
    /* Pack from r = RHO - 1 down to start (most significant digit at r = RHO - 1) */
    for (int r = RHO - 1; r >= start; r--) {
        uint64_t d = (uint64_t)((v[r] * sc) % P);
        key = key * (uint64_t)P + d;
    }
    *out_key = key;
    return 1;
}

/* F_3 bit-sliced addition & LAST-nonzero-entry canonicalization + exact 40-trit base-3 key */
static inline void f3_add(uint64_t a0, uint64_t a1, uint64_t b0, uint64_t b1, uint64_t *r0, uint64_t *r1) {
    uint64_t c = a0 ^ b0;
    uint64_t d = a1 ^ b1;
    *r0 = (a1 & b1) | (c & ~d);
    *r1 = (a0 & b0) | (d & ~c);
}

/* Canonicalize by LAST nonzero row (highest bit index < RHO) and extract exact base-3 key of last K_PACK <= 40 rows */
static inline int f3_canon_last_key(uint64_t r0, uint64_t r1, uint64_t s0, uint64_t s1, uint64_t *out_key) {
    uint64_t nz1 = s0 | s1;
    if (nz1) {
        int msb = 63 - __builtin_clzll(nz1);
        if ((s1 >> (unsigned)msb) & 1ULL) {
            uint64_t t = r0; r0 = r1; r1 = t;
            t = s0; s0 = s1; s1 = t;
        }
    } else {
        uint64_t nz0 = r0 | r1;
        if (!nz0) return 0;
        int msb = 63 - __builtin_clzll(nz0);
        if ((r1 >> (unsigned)msb) & 1ULL) {
            uint64_t t = r0; r0 = r1; r1 = t;
        }
    }
    /* Extract trailing K_PACK <= 40 bits [RHO - K_PACK .. RHO - 1] */
    int start = RHO - K_PACK;
    uint64_t lo0, lo1;
    if (RHO <= 64) {
        lo0 = r0 >> (unsigned)start;
        lo1 = r1 >> (unsigned)start;
    } else if (start >= 64) {
        lo0 = s0 >> (unsigned)(start - 64);
        lo1 = s1 >> (unsigned)(start - 64);
    } else {
        int sh = start;
        lo0 = (r0 >> (unsigned)sh) | (s0 << (unsigned)(64 - sh));
        lo1 = (r1 >> (unsigned)sh) | (s1 << (unsigned)(64 - sh));
    }
    uint64_t key = 0;
    /* Pack in 4-trit chunks (10 chunks = 40 trits, 3^4 = 81) */
    uint64_t mult = 1ULL;
    for (int ch = 0; ch < 10; ch++) {
        uint64_t v = F3_PACK4[(lo0 >> (unsigned)(ch * 4)) & 0xFU][(lo1 >> (unsigned)(ch * 4)) & 0xFU];
        key += v * mult;
        mult *= 81ULL;
    }
    *out_key = key;
    return 1;
}

/* F_5 nibble-SWAR addition & LAST-nonzero-entry canonicalization + exact base-5 key (up to 27 quints) */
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

static inline int f5_canon_last_key(uint64_t r0, uint64_t r1, uint64_t *out_key) {
    int last_val = 0;
    if (r1) {
        int msb = (63 - __builtin_clzll(r1)) & ~3;
        last_val = (int)((r1 >> (unsigned)msb) & 0xFULL);
    } else if (r0) {
        int msb = (63 - __builtin_clzll(r0)) & ~3;
        last_val = (int)((r0 >> (unsigned)msb) & 0xFULL);
    } else {
        return 0;
    }
    int sc = INV_P[last_val];
    if (sc != 1) {
        r0 = swar5_scale(r0, sc);
        r1 = swar5_scale(r1, sc);
    }
    /* Pack trailing K_PACK <= 27 quints (indices RHO-K_PACK .. RHO-1).
     * Since RHO <= 32, shift out bottom (RHO - K_PACK) nibbles! */
    int skip = RHO - K_PACK;
    uint64_t w0, w1;
    if (skip == 0) {
        w0 = r0; w1 = r1;
    } else {
        /* 1 <= skip <= 5 */
        unsigned sh = (unsigned)skip * 4U;
        w0 = (r0 >> sh) | (r1 << (64U - sh));
        w1 = r1 >> sh;
    }
    /* w0 holds 16 nibbles (4 chunks of 4), w1 holds up to 11 nibbles (3 chunks of 4) */
    uint64_t key = F5_PACK4[w0 & 0xFFFFU]
                 + 625ULL * F5_PACK4[(w0 >> 16) & 0xFFFFU]
                 + 390625ULL * F5_PACK4[(w0 >> 32) & 0xFFFFU]
                 + 244140625ULL * F5_PACK4[(w0 >> 48) & 0xFFFFU]
                 + 152587890625ULL * F5_PACK4[w1 & 0xFFFFU]
                 + 95367431640625ULL * F5_PACK4[(w1 >> 16) & 0xFFFFU]
                 + 59604644775390625ULL * F5_PACK4[(w1 >> 32) & 0x0FFFU];
    *out_key = key;
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Mode A: Full exact enumeration without symmetry (qsort + binary search)   */
/* ------------------------------------------------------------------------- */

typedef struct {
    int sz;
    int cols[4];
    int coefs[4];
} Combo;

typedef struct {
    uint64_t key;
    size_t combo_idx;
} SortEntry;

static Combo *COMBOS = NULL;
static size_t COMBOS_N = 0, COMBOS_CAP = 0;
static Combo *ZERO_COMBOS = NULL;
static size_t ZERO_N = 0, ZERO_CAP = 0;
static SortEntry *S_ARR = NULL;
static size_t S_ARR_N = 0;

static int cmp_sort_entry(const void *pa, const void *pb) {
    uint64_t a = ((const SortEntry *)pa)->key;
    uint64_t b = ((const SortEntry *)pb)->key;
    return (a > b) - (a < b);
}

static void add_zero_s(const Combo *cb) {
    if (ZERO_N == ZERO_CAP) {
        if (ZERO_CAP > SIZE_MAX / 2U / sizeof(Combo)) fail_msg(5, "zero_combos size overflow");
        size_t nc = ZERO_CAP ? ZERO_CAP * 2U : 64U;
        ZERO_COMBOS = (Combo *)realloc(ZERO_COMBOS, nc * sizeof(Combo));
        if (!ZERO_COMBOS) fail_msg(2, "OOM zero");
        ZERO_CAP = nc;
    }
    ZERO_COMBOS[ZERO_N++] = *cb;
}

static void store_combo_s(const Combo *cb, uint64_t key) {
    if (COMBOS_N == COMBOS_CAP) {
        size_t elem_sz = sizeof(Combo) > sizeof(SortEntry) ? sizeof(Combo) : sizeof(SortEntry);
        if (COMBOS_CAP > SIZE_MAX / 2U / elem_sz) fail_msg(5, "combos/sarr size overflow");
        size_t nc = COMBOS_CAP ? COMBOS_CAP * 2U : 4096U;
        COMBOS = (Combo *)realloc(COMBOS, nc * sizeof(Combo));
        S_ARR = (SortEntry *)realloc(S_ARR, nc * sizeof(SortEntry));
        if (!COMBOS || !S_ARR) fail_msg(2, "OOM combos/sarr");
        COMBOS_CAP = nc;
    }
    size_t id = COMBOS_N;
    COMBOS[COMBOS_N] = *cb;
    S_ARR[COMBOS_N] = (SortEntry){key, id};
    COMBOS_N++;
}

static void gen_store_rec(int target_sz, int depth, int start_c, Combo *cb, const uint8_t *cur, int max_w) {
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
    if (depth == target_sz) {
        uint64_t key;
        if (!byte_canon_last_key(cur, &key)) {
            record_word_working(cb->cols, cb->coefs, cb->sz, max_w);
            add_zero_s(cb);
        } else {
            store_combo_s(cb, key);
        }
        return;
    }
    uint8_t nxt[MAX_RHO];
    int rem = target_sz - depth - 1;
    for (int c = start_c; c <= N_COLS - 1 - rem; c++) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
        cb->cols[depth] = c;
        int amax = (depth == 0) ? 1 : (P - 1);
        const uint8_t *colp = COL_BYTE + (size_t)c * (size_t)RHO;
        for (int a = 1; a <= amax; a++) {
            cb->coefs[depth] = a;
            if (depth == 0) {
                memcpy(nxt, colp, (size_t)RHO);
            } else {
                for (int r = 0; r < RHO; r++) nxt[r] = (uint8_t)((cur[r] + a * colp[r]) % P);
            }
            gen_store_rec(target_sz, depth + 1, c + 1, cb, nxt, max_w);
            if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
        }
    }
}

static void probe_sorted_arr(const Combo *cb, uint64_t key, int max_w) {
    size_t lo = 0, hi = S_ARR_N;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2U;
        if (S_ARR[mid].key < key) lo = mid + 1U;
        else hi = mid;
    }
    while (lo < S_ARR_N && S_ARR[lo].key == key) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
        const Combo *oc = &COMBOS[S_ARR[lo].combo_idx];
        if (oc->sz + cb->sz <= max_w) {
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
        lo++;
    }
}

static void gen_probe_rec(int target_sz, int depth, int start_c, Combo *cb, const uint8_t *cur, int max_w) {
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
    if (depth == target_sz) {
        uint64_t key;
        if (!byte_canon_last_key(cur, &key)) {
            record_word_working(cb->cols, cb->coefs, cb->sz, max_w);
        } else {
            probe_sorted_arr(cb, key, max_w);
        }
        return;
    }
    uint8_t nxt[MAX_RHO];
    int rem = target_sz - depth - 1;
    for (int c = start_c; c <= N_COLS - 1 - rem; c++) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
        cb->cols[depth] = c;
        int amax = (depth == 0) ? 1 : (P - 1);
        const uint8_t *colp = COL_BYTE + (size_t)c * (size_t)RHO;
        for (int a = 1; a <= amax; a++) {
            cb->coefs[depth] = a;
            if (depth == 0) memcpy(nxt, colp, (size_t)RHO);
            else for (int r = 0; r < RHO; r++) nxt[r] = (uint8_t)((cur[r] + a * colp[r]) % P);
            gen_probe_rec(target_sz, depth + 1, c + 1, cb, nxt, max_w);
            if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
        }
    }
}

static void *worker_full_sort(void *varg) {
    int max_w = *(int *)varg;
    int a_max = (max_w + 1) / 2;
    int a_store = max_w / 2;
    uint8_t zero[MAX_RHO] = {0};
    for (int sz = 1; sz <= a_store; sz++) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
        Combo cb; cb.sz = sz;
        gen_store_rec(sz, 0, 0, &cb, zero, max_w);
    }
    S_ARR_N = COMBOS_N;
    if (S_ARR_N > 1 && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) {
        qsort(S_ARR, S_ARR_N, sizeof(SortEntry), cmp_sort_entry);
    }

    /* Match within S_ARR (equal adjacent keys) */
    size_t i = 0;
    while (i < S_ARR_N && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) {
        size_t j = i + 1;
        while (j < S_ARR_N && S_ARR[j].key == S_ARR[i].key) j++;
        if (j - i > 1) {
            for (size_t u = i; u < j && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); u++) {
                const Combo *ca = &COMBOS[S_ARR[u].combo_idx];
                for (size_t v = u + 1; v < j && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); v++) {
                    const Combo *cb = &COMBOS[S_ARR[v].combo_idx];
                    if (ca->sz + cb->sz <= max_w) {
                        int cols[8], coefs[8];
                        for (int t = 0; t < ca->sz; t++) { cols[t] = ca->cols[t]; coefs[t] = ca->coefs[t]; }
                        for (int sc = 1; sc < P; sc++) {
                            for (int t = 0; t < cb->sz; t++) {
                                cols[ca->sz + t] = cb->cols[t];
                                coefs[ca->sz + t] = (cb->coefs[t] * sc) % P;
                            }
                            record_word_working(cols, coefs, ca->sz + cb->sz, max_w);
                            if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
                        }
                    }
                }
            }
        }
        i = j;
    }

    /* Probe sz == a_max when max_w is odd (a_max > a_store) */
    if (a_max > a_store && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) {
        Combo cb; cb.sz = a_max;
        gen_probe_rec(a_max, 0, 0, &cb, zero, max_w);
    }

    /* Pairwise zero-sum combos */
    for (size_t u = 0; u < ZERO_N && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); u++) {
        for (size_t v = u + 1; v < ZERO_N && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); v++) {
            if (ZERO_COMBOS[u].sz + ZERO_COMBOS[v].sz <= max_w) {
                int cols[8], coefs[8];
                for (int t = 0; t < ZERO_COMBOS[u].sz; t++) {
                    cols[t] = ZERO_COMBOS[u].cols[t]; coefs[t] = ZERO_COMBOS[u].coefs[t];
                }
                for (int sc = 1; sc < P; sc++) {
                    for (int t = 0; t < ZERO_COMBOS[v].sz; t++) {
                        cols[ZERO_COMBOS[u].sz + t] = ZERO_COMBOS[v].cols[t];
                        coefs[ZERO_COMBOS[u].sz + t] = (ZERO_COMBOS[v].coefs[t] * sc) % P;
                    }
                    record_word_working(cols, coefs, ZERO_COMBOS[u].sz + ZERO_COMBOS[v].sz, max_w);
                    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
                }
            }
        }
    }
    free(S_ARR); S_ARR = NULL;
    free(COMBOS); COMBOS = NULL; COMBOS_N = COMBOS_CAP = 0;
    free(ZERO_COMBOS); ZERO_COMBOS = NULL; ZERO_N = ZERO_CAP = 0;
    return NULL;
}

/* ------------------------------------------------------------------------- */
/* Fast 64-bit LSD/Bucket Radix Sort helpers (for orbit-reduced arrays)      */
/* ------------------------------------------------------------------------- */

/* Sort array of uint64_t keys using 24-bit top-bucket counting sort + in-bucket insertion/quicksort.
 * Also outputs bucket directory dir[0 .. (1<<24)] for O(1) bucket jump + tiny binary search! */
#define DIR_BITS 24U
#define DIR_N (1U << DIR_BITS)
#define DIR_SHIFT (64U - DIR_BITS)

static inline void sort_u64_small(uint64_t *a, size_t n) {
    /* Insertion sort for small buckets (n <= 32), iterative quicksort for larger */
    if (n <= 32) {
        for (size_t i = 1; i < n; i++) {
            uint64_t v = a[i];
            size_t j = i;
            while (j > 0 && a[j - 1] > v) { a[j] = a[j - 1]; j--; }
            a[j] = v;
        }
        return;
    }
    /* Standard qsort fallback for rare larger buckets */
    size_t sp = 0;
    size_t st_lo[64], st_hi[64];
    st_lo[sp] = 0; st_hi[sp] = n - 1; sp++;
    while (sp > 0) {
        sp--;
        size_t lo = st_lo[sp], hi = st_hi[sp];
        while (hi > lo) {
            if (hi - lo <= 16) {
                for (size_t i = lo + 1; i <= hi; i++) {
                    uint64_t v = a[i];
                    size_t j = i;
                    while (j > lo && a[j - 1] > v) { a[j] = a[j - 1]; j--; }
                    a[j] = v;
                }
                break;
            }
            uint64_t piv = a[lo + (hi - lo) / 2U];
            size_t i = lo, j = hi;
            for (;;) {
                while (a[i] < piv) i++;
                while (a[j] > piv) j--;
                if (i >= j) break;
                uint64_t t = a[i]; a[i] = a[j]; a[j] = t;
                i++; j--;
            }
            if (j - lo < hi - j) {
                if (j + 1 < hi) { st_lo[sp] = j + 1; st_hi[sp] = hi; sp++; }
                hi = j;
            } else {
                if (lo < j) { st_lo[sp] = lo; st_hi[sp] = j; sp++; }
                lo = j + 1;
            }
        }
    }
}

typedef struct {
    int tid, nthreads;
    uint64_t *arr;
    const uint32_t *dir;
    uint32_t nbuckets;
} SortBktArg;

static void *worker_sort_buckets(void *varg) {
    SortBktArg *a = (SortBktArg *)varg;
    for (uint32_t b = (uint32_t)a->tid; b < a->nbuckets; b += (uint32_t)a->nthreads) {
        uint32_t s = a->dir[b], e = a->dir[b + 1];
        if (e - s > 1U) sort_u64_small(a->arr + s, (size_t)(e - s));
    }
    return NULL;
}

static inline int bsearch_u64_range(const uint64_t *arr, uint32_t lo, uint32_t hi, uint64_t key) {
    while (lo < hi) {
        uint32_t mid = lo + ((hi - lo) >> 1);
        uint64_t v = arr[mid];
        if (v == key) return 1;
        if (v < key) lo = mid + 1U;
        else hi = mid;
    }
    return 0;
}

/* ------------------------------------------------------------------------- */
/* Mode B: Orbit-reduced exact sorted-array MITM for W <= 5 (general p)      */
/* ------------------------------------------------------------------------- */

typedef struct {
    uint64_t key;
    uint32_t info; /* (c1 << 17) | (c2 << 4) | a2 */
} PairRec;

static PairRec *P_ARR = NULL;
static size_t P_ARR_N = 0;
static uint32_t *P_DIR = NULL;
static unsigned P_SHIFT = 44U;

static int cmp_pair_rec(const void *pa, const void *pb) {
    uint64_t a = ((const PairRec *)pa)->key;
    uint64_t b = ((const PairRec *)pb)->key;
    return (a > b) - (a < b);
}

static void probe_sorted_w5(const uint8_t *v, const int *lcols, const int *lcoefs, int lcnt, int max_w) {
    uint64_t key;
    if (!byte_canon_last_key(v, &key)) {
        record_word_working(lcols, lcoefs, lcnt, max_w);
        return;
    }
    uint32_t b = (uint32_t)(key >> P_SHIFT);
    uint32_t lo = P_DIR[b], hi = P_DIR[b + 1];
    while (lo < hi) {
        uint32_t mid = lo + ((hi - lo) >> 1);
        if (P_ARR[mid].key < key) lo = mid + 1U;
        else hi = mid;
    }
    while (lo < P_DIR[b + 1] && P_ARR[lo].key == key) {
        uint32_t info = P_ARR[lo].info;
        int b1 = (int)(info >> 17);
        int b2 = (int)((info >> 4) & 0x1FFFU);
        int ba2 = (int)(info & 0xFU);
        int rcnt = (ba2 == 0) ? 1 : 2;
        if (lcnt + rcnt <= max_w) {
            int cols[6], coefs[6];
            for (int t = 0; t < lcnt; t++) { cols[t] = lcols[t]; coefs[t] = lcoefs[t]; }
            for (int sc = 1; sc < P; sc++) {
                cols[lcnt] = b1; coefs[lcnt] = sc;
                if (rcnt == 2) { cols[lcnt + 1] = b2; coefs[lcnt + 1] = (ba2 * sc) % P; }
                record_word_working(cols, coefs, lcnt + rcnt, max_w);
            }
        }
        lo++;
    }
}

typedef struct { int tid, nthreads, max_w; } W5Arg;

static void *worker_sort_w5(void *varg) {
    W5Arg *a = (W5Arg *)varg;
    uint8_t v1[MAX_RHO], v2[MAX_RHO];
    size_t work_idx = 0;
    for (int oi = 0; oi < NUM_ORBITS; oi++) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
        int x0 = ORB_START[oi];
        const uint8_t *cx0 = COL_BYTE + (size_t)x0 * (size_t)RHO;
        if (oi % a->nthreads == a->tid) {
            int lc[1] = {x0}, lv[1] = {1};
            probe_sorted_w5(cx0, lc, lv, 1, a->max_w);
        }
        if (a->max_w <= 3) continue;
        for (int c1 = x0 + 1; c1 < N_COLS; c1++) {
            if ((work_idx++) % (size_t)a->nthreads != (size_t)a->tid) continue;
            if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
            const uint8_t *cc1 = COL_BYTE + (size_t)c1 * (size_t)RHO;
            for (int a1 = 1; a1 < P; a1++) {
                for (int r = 0; r < RHO; r++) v1[r] = (uint8_t)((cx0[r] + a1 * cc1[r]) % P);
                int lc2[2] = {x0, c1}, lv2[2] = {1, a1};
                probe_sorted_w5(v1, lc2, lv2, 2, a->max_w);
                if (a->max_w <= 4) continue;
                for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
                    const uint8_t *cc2 = COL_BYTE + (size_t)c2 * (size_t)RHO;
                    for (int a2 = 1; a2 < P; a2++) {
                        for (int r = 0; r < RHO; r++) v2[r] = (uint8_t)((v1[r] + a2 * cc2[r]) % P);
                        int lc3[3] = {x0, c1, c2}, lv3[3] = {1, a1, a2};
                        probe_sorted_w5(v2, lc3, lv3, 3, a->max_w);
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_orb_sort_w5(int max_w, int nthreads) {
    size_t max_pairs = (size_t)N_COLS + ((max_w >= 2) ? (size_t)N_COLS * (size_t)(N_COLS - 1) / 2U * (size_t)(P - 1) : 0U);
    P_ARR = (PairRec *)malloc((max_pairs + 16U) * sizeof(PairRec));
    if (!P_ARR) fail_msg(2, "OOM P_ARR");
    P_ARR_N = 0;
    uint8_t vs[MAX_RHO];
    uint64_t key;
    for (int c1 = 0; c1 < N_COLS && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); c1++) {
        const uint8_t *cc1 = COL_BYTE + (size_t)c1 * (size_t)RHO;
        if (byte_canon_last_key(cc1, &key)) {
            P_ARR[P_ARR_N++] = (PairRec){key, ((uint32_t)c1 << 17)};
        } else {
            int cols[1] = {c1}, coefs[1] = {1};
            record_word_working(cols, coefs, 1, max_w);
        }
    }
    if (max_w >= 2 && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) {
        for (int c1 = 0; c1 < N_COLS && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); c1++) {
            const uint8_t *cc1 = COL_BYTE + (size_t)c1 * (size_t)RHO;
            for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                const uint8_t *cc2 = COL_BYTE + (size_t)c2 * (size_t)RHO;
                for (int a2 = 1; a2 < P; a2++) {
                    for (int r = 0; r < RHO; r++) vs[r] = (uint8_t)((cc1[r] + a2 * cc2[r]) % P);
                    if (byte_canon_last_key(vs, &key)) {
                        P_ARR[P_ARR_N++] = (PairRec){key, ((uint32_t)c1 << 17) | ((uint32_t)c2 << 4) | (uint32_t)a2};
                    } else {
                        int cols[2] = {c1, c2}, coefs[2] = {1, a2};
                        record_word_working(cols, coefs, 2, max_w);
                    }
                }
            }
        }
    }
    /* Compute shift so top 20 bits span max possible key POW_P[K_PACK] */
    uint64_t max_k = POW_P[K_PACK];
    unsigned bits = 1U;
    while (bits < 64U && (1ULL << bits) < max_k) bits++;
    P_SHIFT = (bits > 20U) ? (bits - 20U) : 0U;
    uint32_t nbkt = (uint32_t)((max_k >> P_SHIFT) + 2U);
    if (nbkt > (1U << 21)) { P_SHIFT++; nbkt = (uint32_t)((max_k >> P_SHIFT) + 2U); }

    if (P_ARR_N > 0xFFFFFFFFULL) fail_msg(5, "P_ARR exceeds uint32_t dir limit");
    /* Sort P_ARR via counting-bucket distribution + in-bucket qsort (zero hash table!) */
    P_DIR = (uint32_t *)calloc((size_t)nbkt + 1U, sizeof(uint32_t));
    PairRec *tmp = (PairRec *)malloc((P_ARR_N + 1U) * sizeof(PairRec));
    if (!P_DIR || !tmp) fail_msg(2, "OOM P_DIR/tmp");
    for (size_t i = 0; i < P_ARR_N; i++) P_DIR[(P_ARR[i].key >> P_SHIFT) + 1U]++;
    for (uint32_t b = 1; b <= nbkt; b++) P_DIR[b] += P_DIR[b - 1];
    uint32_t *cur = (uint32_t *)malloc((size_t)nbkt * sizeof(uint32_t));
    if (!cur) fail_msg(2, "OOM cur");
    memcpy(cur, P_DIR, (size_t)nbkt * sizeof(uint32_t));
    for (size_t i = 0; i < P_ARR_N; i++) {
        uint32_t b = (uint32_t)(P_ARR[i].key >> P_SHIFT);
        tmp[cur[b]++] = P_ARR[i];
    }
    free(cur);
    free(P_ARR);
    P_ARR = tmp;
    for (uint32_t b = 0; b < nbkt; b++) {
        uint32_t s = P_DIR[b], e = P_DIR[b + 1];
        if (e - s > 1U) qsort(P_ARR + s, (size_t)(e - s), sizeof(PairRec), cmp_pair_rec);
    }

    if (!atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) {
        pthread_t th[16];
        W5Arg args[16];
        for (int t = 0; t < nthreads; t++) args[t] = (W5Arg){t, nthreads, max_w};
        spawn_threads(th, nthreads, worker_sort_w5, args, sizeof(W5Arg));
    }

    free(P_ARR); P_ARR = NULL;
    free(P_DIR); P_DIR = NULL;
}

/* ------------------------------------------------------------------------- */
/* Mode C: Orbit-reduced F_3 exact base-3 64-bit sorted-array MITM (W=6)     */
/* ZERO hash tables, ZERO Bloom filters!                                     */
/* ------------------------------------------------------------------------- */

static uint64_t *S_KEYS = NULL;
static uint32_t *S_DIR = NULL;
static unsigned S_SHIFT = 38U;
static uint32_t S_NBUCKETS = 0;

typedef struct { uint64_t key; int i, j, k; uint8_t aj, ak; } F3Hit;
static F3Hit *S_F3_HITS = NULL;
static size_t S_F3_HITS_N = 0, S_F3_HITS_CAP = 0;
static atomic_int S_OVERFLOW = 0;
static pthread_mutex_t S_LOCK = PTHREAD_MUTEX_INITIALIZER;

typedef struct { int tid, nthreads; uint64_t *bkt; } F3SortArg;

static uint8_t IS_LEADER[MAX_N];

/* Case 2 for weight-6 words: 4 distinct orbit leaders + 2 columns (sorted array, zero hash table) */
static void run_case2_leaders4_sort(int max_w) {
    if (NUM_ORBITS < 4) return;
    size_t max_pairs = (size_t)N_COLS * (size_t)(N_COLS - 1) / 2U * (size_t)(P - 1);
    P_ARR = (PairRec *)malloc((max_pairs + 16U) * sizeof(PairRec));
    if (!P_ARR) fail_msg(2, "OOM P_ARR c2");
    P_ARR_N = 0;
    uint8_t vs[MAX_RHO];
    uint64_t key;
    for (int c1 = 0; c1 < N_COLS; c1++) {
        const uint8_t *cc1 = COL_BYTE + (size_t)c1 * (size_t)RHO;
        for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
            const uint8_t *cc2 = COL_BYTE + (size_t)c2 * (size_t)RHO;
            for (int a2 = 1; a2 < P; a2++) {
                for (int r = 0; r < RHO; r++) vs[r] = (uint8_t)((cc1[r] + a2 * cc2[r]) % P);
                if (byte_canon_last_key(vs, &key)) {
                    P_ARR[P_ARR_N++] = (PairRec){key, ((uint32_t)c1 << 17) | ((uint32_t)c2 << 4) | (uint32_t)a2};
                }
            }
        }
    }
    uint64_t max_k = POW_P[K_PACK];
    unsigned bits = 1U;
    while (bits < 64U && (1ULL << bits) < max_k) bits++;
    P_SHIFT = (bits > 20U) ? (bits - 20U) : 0U;
    uint32_t nbkt = (uint32_t)((max_k >> P_SHIFT) + 2U);
    if (nbkt > (1U << 21)) { P_SHIFT++; nbkt = (uint32_t)((max_k >> P_SHIFT) + 2U); }
    if (P_ARR_N > 0xFFFFFFFFULL) fail_msg(5, "P_ARR c2 exceeds uint32_t dir limit");
    P_DIR = (uint32_t *)calloc((size_t)nbkt + 1U, sizeof(uint32_t));
    PairRec *tmp = (PairRec *)malloc((P_ARR_N + 1U) * sizeof(PairRec));
    if (!P_DIR || !tmp) fail_msg(2, "OOM P_DIR c2");
    for (size_t i = 0; i < P_ARR_N; i++) P_DIR[(P_ARR[i].key >> P_SHIFT) + 1U]++;
    for (uint32_t b = 1; b <= nbkt; b++) P_DIR[b] += P_DIR[b - 1];
    uint32_t *cur = (uint32_t *)malloc((size_t)nbkt * sizeof(uint32_t));
    if (!cur) fail_msg(2, "OOM cur c2");
    memcpy(cur, P_DIR, (size_t)nbkt * sizeof(uint32_t));
    for (size_t i = 0; i < P_ARR_N; i++) {
        uint32_t b = (uint32_t)(P_ARR[i].key >> P_SHIFT);
        tmp[cur[b]++] = P_ARR[i];
    }
    free(cur); free(P_ARR); P_ARR = tmp;
    for (uint32_t b = 0; b < nbkt; b++) {
        uint32_t s = P_DIR[b], e = P_DIR[b + 1];
        if (e - s > 1U) qsort(P_ARR + s, (size_t)(e - s), sizeof(PairRec), cmp_pair_rec);
    }

    uint8_t s1[MAX_RHO], s2[MAX_RHO], s3[MAX_RHO];
    for (int o0 = 0; o0 < NUM_ORBITS && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); o0++) {
        int x0 = ORB_START[o0];
        const uint8_t *v0 = COL_BYTE + (size_t)x0 * (size_t)RHO;
        for (int o1 = o0 + 1; o1 < NUM_ORBITS && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); o1++) {
            int x1 = ORB_START[o1];
            const uint8_t *v1 = COL_BYTE + (size_t)x1 * (size_t)RHO;
            for (int a1 = 1; a1 < P; a1++) {
                for (int r = 0; r < RHO; r++) s1[r] = (uint8_t)((v0[r] + a1 * v1[r]) % P);
                for (int o2 = o1 + 1; o2 < NUM_ORBITS && !atomic_load_explicit(&STOP_FLAG, memory_order_relaxed); o2++) {
                    int x2 = ORB_START[o2];
                    const uint8_t *v2 = COL_BYTE + (size_t)x2 * (size_t)RHO;
                    for (int a2 = 1; a2 < P; a2++) {
                        for (int r = 0; r < RHO; r++) s2[r] = (uint8_t)((s1[r] + a2 * v2[r]) % P);
                        for (int o3 = o2 + 1; o3 < NUM_ORBITS; o3++) {
                            int x3 = ORB_START[o3];
                            const uint8_t *v3 = COL_BYTE + (size_t)x3 * (size_t)RHO;
                            for (int a3 = 1; a3 < P; a3++) {
                                for (int r = 0; r < RHO; r++) s3[r] = (uint8_t)((s2[r] + a3 * v3[r]) % P);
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

/* Pass 1: count bucket frequencies of LHS = x0 + a1*c1 + a2*c2 (exact 3-col LHS) */
static void *worker_f3_count(void *varg) {
    F3SortArg *a = (F3SortArg *)varg;
    uint64_t *cnt = a->bkt;
    size_t work = 0;
    for (int oi = 0; oi < NUM_ORBITS; oi++) {
        int x0 = ORB_START[oi];
        uint64_t x00 = F3_B0_0[x0], x01 = F3_B1_0[x0], x00h = F3_B0_1[x0], x01h = F3_B1_1[x0];
        for (int c1 = x0 + 1; c1 < N_COLS; c1++) {
            if ((work++) % (size_t)a->nthreads != (size_t)a->tid) continue;
            uint64_t a0 = F3_B0_0[c1], a1 = F3_B1_0[c1], a0h = F3_B0_1[c1], a1h = F3_B1_1[c1];
            for (int s1 = 0; s1 < 2; s1++) {
                uint64_t t0, t1, t0h, t1h, key;
                f3_add(x00, x01, s1 ? a1 : a0, s1 ? a0 : a1, &t0, &t1);
                f3_add(x00h, x01h, s1 ? a1h : a0h, s1 ? a0h : a1h, &t0h, &t1h);
                for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                    uint64_t b0 = F3_B0_0[c2], b1 = F3_B1_0[c2], b0h = F3_B0_1[c2], b1h = F3_B1_1[c2];
                    for (int s2 = 0; s2 < 2; s2++) {
                        uint64_t r0, r1, r0h, r1h;
                        f3_add(t0, t1, s2 ? b1 : b0, s2 ? b0 : b1, &r0, &r1);
                        f3_add(t0h, t1h, s2 ? b1h : b0h, s2 ? b0h : b1h, &r0h, &r1h);
                        if (f3_canon_last_key(r0, r1, r0h, r1h, &key)) cnt[key >> S_SHIFT]++;
                    }
                }
            }
        }
    }
    return NULL;
}

/* Pass 2: scatter keys into per-thread bucket slices (wait-free!) */
static void *worker_f3_scatter(void *varg) {
    F3SortArg *a = (F3SortArg *)varg;
    uint64_t *off = a->bkt;
    size_t work = 0;
    for (int oi = 0; oi < NUM_ORBITS; oi++) {
        int x0 = ORB_START[oi];
        uint64_t x00 = F3_B0_0[x0], x01 = F3_B1_0[x0], x00h = F3_B0_1[x0], x01h = F3_B1_1[x0];
        for (int c1 = x0 + 1; c1 < N_COLS; c1++) {
            if ((work++) % (size_t)a->nthreads != (size_t)a->tid) continue;
            uint64_t a0 = F3_B0_0[c1], a1 = F3_B1_0[c1], a0h = F3_B0_1[c1], a1h = F3_B1_1[c1];
            for (int s1 = 0; s1 < 2; s1++) {
                uint64_t t0, t1, t0h, t1h, key;
                f3_add(x00, x01, s1 ? a1 : a0, s1 ? a0 : a1, &t0, &t1);
                f3_add(x00h, x01h, s1 ? a1h : a0h, s1 ? a0h : a1h, &t0h, &t1h);
                for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                    uint64_t b0 = F3_B0_0[c2], b1 = F3_B1_0[c2], b0h = F3_B0_1[c2], b1h = F3_B1_1[c2];
                    for (int s2 = 0; s2 < 2; s2++) {
                        uint64_t r0, r1, r0h, r1h;
                        f3_add(t0, t1, s2 ? b1 : b0, s2 ? b0 : b1, &r0, &r1);
                        f3_add(t0h, t1h, s2 ? b1h : b0h, s2 ? b0h : b1h, &r0h, &r1h);
                        if (f3_canon_last_key(r0, r1, r0h, r1h, &key)) S_KEYS[off[key >> S_SHIFT]++] = key;
                    }
                }
            }
        }
    }
    return NULL;
}

typedef struct { uint64_t key; uint32_t lo, hi; int i, j, k; uint8_t aj, ak; } F3SPipe;
#define S_PIPE_N 64U
#define S_PIPE_MASK (S_PIPE_N - 1U)

static inline void f3s_stage2_finish(const F3SPipe *it) {
    if (it->lo < it->hi && bsearch_u64_range(S_KEYS, it->lo, it->hi, it->key)) {
        pthread_mutex_lock(&S_LOCK);
        if (S_F3_HITS_N < S_F3_HITS_CAP) {
            S_F3_HITS[S_F3_HITS_N++] = (F3Hit){it->key, it->i, it->j, it->k, it->aj, it->ak};
        } else {
            atomic_store_explicit(&S_OVERFLOW, 1, memory_order_relaxed);
        }
        pthread_mutex_unlock(&S_LOCK);
    }
}

static atomic_int S_F3_NEXT_I = 0;
static void *worker_f3_sprobe(void *varg) {
    (void)varg;
    F3SPipe p1[S_PIPE_N], p2[S_PIPE_N];
    uint32_t h1 = 0, c1 = 0, h2 = 0, c2 = 0;
    for (;;) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed) ||
            atomic_load_explicit(&S_OVERFLOW, memory_order_relaxed)) break;
        int i = atomic_fetch_add_explicit(&S_F3_NEXT_I, 1, memory_order_relaxed);
        if (i >= N_COLS) break;
        if (IS_LEADER[i]) continue;
        uint64_t i0 = F3_B0_0[i], i1 = F3_B1_0[i], i0h = F3_B0_1[i], i1h = F3_B1_1[i];
        uint64_t key;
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
                        if (f3_canon_last_key(r0, r1, r0h, r1h, &key)) {
                            uint64_t b = key >> S_SHIFT;
                            __builtin_prefetch(&S_DIR[b], 0, 0);
                            if (c1 == S_PIPE_N) {
                                F3SPipe it = p1[h1];
                                uint64_t b1 = it.key >> S_SHIFT;
                                it.lo = S_DIR[b1];
                                it.hi = S_DIR[b1 + 1U];
                                if (it.lo < it.hi) {
                                    __builtin_prefetch(&S_KEYS[it.lo + ((it.hi - it.lo) >> 1)], 0, 0);
                                    if (c2 == S_PIPE_N) f3s_stage2_finish(&p2[h2]);
                                    else c2++;
                                    p2[h2] = it;
                                    h2 = (h2 + 1U) & S_PIPE_MASK;
                                }
                            } else {
                                c1++;
                            }
                            p1[h1] = (F3SPipe){key, 0, 0, i, j, k, (uint8_t)(aj ? 2 : 1), (uint8_t)(ak ? 2 : 1)};
                            h1 = (h1 + 1U) & S_PIPE_MASK;
                        }
                    }
                }
            }
        }
    }
    uint32_t s1 = (c1 == S_PIPE_N) ? h1 : 0U;
    for (uint32_t q = 0; q < c1; q++) {
        F3SPipe it = p1[(s1 + q) & S_PIPE_MASK];
        uint64_t b1 = it.key >> S_SHIFT;
        it.lo = S_DIR[b1];
        it.hi = S_DIR[b1 + 1U];
        f3s_stage2_finish(&it);
    }
    uint32_t s2 = (c2 == S_PIPE_N) ? h2 : 0U;
    for (uint32_t q = 0; q < c2; q++) f3s_stage2_finish(&p2[(s2 + q) & S_PIPE_MASK]);
    return NULL;
}

static int cmp_f3hit(const void *pa, const void *pb) {
    uint64_t a = ((const F3Hit *)pa)->key, b = ((const F3Hit *)pb)->key;
    return (a > b) - (a < b);
}

static void f3s_verify_key(uint64_t key, int x0, int c1, int c2, int a1, int a2) {
    size_t lo = 0, hi = S_F3_HITS_N;
    while (lo < hi) {
        size_t mid = lo + ((hi - lo) >> 1);
        if (S_F3_HITS[mid].key < key) lo = mid + 1U;
        else hi = mid;
    }
    while (lo < S_F3_HITS_N && S_F3_HITS[lo].key == key) {
        F3Hit h = S_F3_HITS[lo];
        for (int sc = 1; sc <= 2; sc++) {
            int cols[6], coefs[6], cnt = 0;
            cols[cnt] = x0; coefs[cnt] = 1; cnt++;
            if (c1 >= 0) { cols[cnt] = c1; coefs[cnt] = a1; cnt++; }
            if (c2 >= 0) { cols[cnt] = c2; coefs[cnt] = a2; cnt++; }
            cols[cnt] = h.i; coefs[cnt] = sc; cnt++;
            if (h.j >= 0) { cols[cnt] = h.j; coefs[cnt] = (h.aj * sc) % 3; cnt++; }
            if (h.k >= 0) { cols[cnt] = h.k; coefs[cnt] = (h.ak * sc) % 3; cnt++; }
            record_word_working(cols, coefs, cnt, 6);
        }
        lo++;
    }
}

typedef struct { int tid, nthreads; } ThrArg;

static void *worker_f3_sverify(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    size_t work = 0;
    for (int oi = 0; oi < NUM_ORBITS; oi++) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
        int x0 = ORB_START[oi];
        uint64_t x00 = F3_B0_0[x0], x01 = F3_B1_0[x0], x00h = F3_B0_1[x0], x01h = F3_B1_1[x0];
        uint64_t key;
        if (oi % a->nthreads == a->tid && f3_canon_last_key(x00, x01, x00h, x01h, &key)) {
            f3s_verify_key(key, x0, -1, -1, 0, 0);
        }
        for (int c1 = x0 + 1; c1 < N_COLS; c1++) {
            if ((work++) % (size_t)a->nthreads != (size_t)a->tid) continue;
            if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
            uint64_t a0 = F3_B0_0[c1], a1 = F3_B1_0[c1], a0h = F3_B0_1[c1], a1h = F3_B1_1[c1];
            for (int s1 = 0; s1 < 2; s1++) {
                uint64_t t0, t1, t0h, t1h;
                f3_add(x00, x01, s1 ? a1 : a0, s1 ? a0 : a1, &t0, &t1);
                f3_add(x00h, x01h, s1 ? a1h : a0h, s1 ? a0h : a1h, &t0h, &t1h);
                if (f3_canon_last_key(t0, t1, t0h, t1h, &key)) f3s_verify_key(key, x0, c1, -1, s1 ? 2 : 1, 0);
                for (int c2 = c1 + 1; c2 < N_COLS; c2++) {
                    uint64_t b0 = F3_B0_0[c2], b1 = F3_B1_0[c2], b0h = F3_B0_1[c2], b1h = F3_B1_1[c2];
                    for (int s2 = 0; s2 < 2; s2++) {
                        uint64_t r0, r1, r0h, r1h;
                        f3_add(t0, t1, s2 ? b1 : b0, s2 ? b0 : b1, &r0, &r1);
                        f3_add(t0h, t1h, s2 ? b1h : b0h, s2 ? b0h : b1h, &r0h, &r1h);
                        if (f3_canon_last_key(r0, r1, r0h, r1h, &key)) {
                            f3s_verify_key(key, x0, c1, c2, s1 ? 2 : 1, s2 ? 2 : 1);
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_orb_sort_f3_w6(int nthreads) {
    run_orb_sort_w5(5, nthreads);
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
    run_case2_leaders4_sort(6);
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;

    uint64_t max_k = POW_P[K_PACK];
    unsigned bits = 1U;
    while (bits < 64U && (1ULL << bits) < max_k) bits++;
    unsigned dbits = (N_COLS > 400) ? 26U : 16U;
    S_SHIFT = (bits > dbits) ? (bits - dbits) : 0U;
    S_NBUCKETS = (uint32_t)((max_k >> S_SHIFT) + 2U);

    uint64_t *per_t_bkt[16];
    for (int t = 0; t < nthreads; t++) {
        per_t_bkt[t] = (uint64_t *)calloc((size_t)S_NBUCKETS, sizeof(uint64_t));
        if (!per_t_bkt[t]) fail_msg(2, "OOM f3 counts");
    }
    pthread_t th[16];
    F3SortArg args[16];
    for (int t = 0; t < nthreads; t++) args[t] = (F3SortArg){t, nthreads, per_t_bkt[t]};
    spawn_threads(th, nthreads, worker_f3_count, args, sizeof(F3SortArg));

    void *dptr = NULL;
    size_t dbytes = ((size_t)S_NBUCKETS + 16U) * sizeof(uint32_t);
    if (posix_memalign(&dptr, 2U * 1024U * 1024U, dbytes) != 0) fail_msg(2, "OOM S_DIR");
    S_DIR = (uint32_t *)dptr;
#ifdef MADV_HUGEPAGE
    (void)madvise(S_DIR, dbytes, MADV_HUGEPAGE);
#endif
    uint64_t total = 0;
    for (uint32_t b = 0; b < S_NBUCKETS; b++) {
        if (total > 0xFFFFFFFFULL) fail_msg(5, "total keys exceed uint32_t dir limit");
        S_DIR[b] = (uint32_t)total;
        for (int t = 0; t < nthreads; t++) {
            uint64_t c = per_t_bkt[t][b];
            if (total > 0xFFFFFFFFULL - c) fail_msg(5, "total keys exceed uint32_t dir limit");
            per_t_bkt[t][b] = total;
            total += c;
        }
    }
    if (total > 0xFFFFFFFFULL) fail_msg(5, "total keys exceed uint32_t dir limit");
    S_DIR[S_NBUCKETS] = (uint32_t)total;

    void *ptr = NULL;
    size_t kbytes = (size_t)(total + 16U) * sizeof(uint64_t);
    if (posix_memalign(&ptr, 2U * 1024U * 1024U, kbytes) != 0) fail_msg(2, "OOM S_KEYS");
    S_KEYS = (uint64_t *)ptr;
#ifdef MADV_HUGEPAGE
    (void)madvise(S_KEYS, kbytes, MADV_HUGEPAGE);
#endif

    spawn_threads(th, nthreads, worker_f3_scatter, args, sizeof(F3SortArg));
    for (int t = 0; t < nthreads; t++) free(per_t_bkt[t]);

    SortBktArg sba[16];
    for (int t = 0; t < nthreads; t++) sba[t] = (SortBktArg){t, nthreads, S_KEYS, S_DIR, S_NBUCKETS};
    spawn_threads(th, nthreads, worker_sort_buckets, sba, sizeof(SortBktArg));

    S_F3_HITS_CAP = 10000000;
    S_F3_HITS_N = 0;
    atomic_store_explicit(&S_OVERFLOW, 0, memory_order_relaxed);
    atomic_store_explicit(&S_F3_NEXT_I, 0, memory_order_relaxed);
    S_F3_HITS = (F3Hit *)malloc(S_F3_HITS_CAP * sizeof(F3Hit));
    if (!S_F3_HITS) fail_msg(2, "OOM S_F3_HITS");

    ThrArg ta[16];
    for (int t = 0; t < nthreads; t++) ta[t] = (ThrArg){t, nthreads};
    spawn_threads(th, nthreads, worker_f3_sprobe, ta, sizeof(ThrArg));
    if (atomic_load_explicit(&S_OVERFLOW, memory_order_relaxed)) fail_msg(5, "F3 sort hit buffer overflow (fail closed)");

    free(S_KEYS); S_KEYS = NULL;
    free(S_DIR); S_DIR = NULL;

    if (S_F3_HITS_N > 0) {
        if (S_F3_HITS_N > 1) qsort(S_F3_HITS, S_F3_HITS_N, sizeof(F3Hit), cmp_f3hit);
        spawn_threads(th, nthreads, worker_f3_sverify, ta, sizeof(ThrArg));
    }
    free(S_F3_HITS); S_F3_HITS = NULL;
}

/* ------------------------------------------------------------------------- */
/* Mode D: Orbit-reduced F_5 exact base-5 64-bit sorted-array MITM (W=6,7)   */
/* ZERO hash tables, ZERO Bloom filters!                                     */
/* ------------------------------------------------------------------------- */

typedef struct { uint64_t key; int x0, c1, c2, c3; uint8_t a1, a2, a3; } F5Hit;
static F5Hit *S_F5_HITS = NULL;
static size_t S_F5_HITS_N = 0, S_F5_HITS_CAP = 0;
static int S_F5_MAX_W = 7;

static int S_F5_SKIP_LEADER_I = 0;

static void *worker_f5_count(void *varg) {
    F3SortArg *a = (F3SortArg *)varg;
    uint64_t *cnt = a->bkt;
    for (int i = a->tid; i < N_COLS; i += a->nthreads) {
        if (S_F5_SKIP_LEADER_I && IS_LEADER[i]) continue;
        uint64_t i0 = F5_C0[i][1], i1 = F5_C1[i][1], key;
        for (int j = i + 1; j < N_COLS; j++) {
            for (int aj = 1; aj < 5; aj++) {
                uint64_t s0 = swar5_add(i0, F5_C0[j][aj]);
                uint64_t s1 = swar5_add(i1, F5_C1[j][aj]);
                for (int k = j + 1; k < N_COLS; k++) {
                    for (int ak = 1; ak < 5; ak++) {
                        uint64_t r0 = swar5_add(s0, F5_C0[k][ak]);
                        uint64_t r1 = swar5_add(s1, F5_C1[k][ak]);
                        if (f5_canon_last_key(r0, r1, &key)) cnt[key >> S_SHIFT]++;
                    }
                }
            }
        }
    }
    return NULL;
}

static void *worker_f5_scatter(void *varg) {
    F3SortArg *a = (F3SortArg *)varg;
    uint64_t *off = a->bkt;
    for (int i = a->tid; i < N_COLS; i += a->nthreads) {
        if (S_F5_SKIP_LEADER_I && IS_LEADER[i]) continue;
        uint64_t i0 = F5_C0[i][1], i1 = F5_C1[i][1], key;
        for (int j = i + 1; j < N_COLS; j++) {
            for (int aj = 1; aj < 5; aj++) {
                uint64_t s0 = swar5_add(i0, F5_C0[j][aj]);
                uint64_t s1 = swar5_add(i1, F5_C1[j][aj]);
                for (int k = j + 1; k < N_COLS; k++) {
                    for (int ak = 1; ak < 5; ak++) {
                        uint64_t r0 = swar5_add(s0, F5_C0[k][ak]);
                        uint64_t r1 = swar5_add(s1, F5_C1[k][ak]);
                        if (f5_canon_last_key(r0, r1, &key)) S_KEYS[off[key >> S_SHIFT]++] = key;
                    }
                }
            }
        }
    }
    return NULL;
}

typedef struct { uint64_t key; uint32_t lo, hi; int x0, c1, c2, c3; uint8_t a1, a2, a3; } F5SPipe;

static inline void f5s_stage2_finish(const F5SPipe *it) {
    if (it->lo < it->hi && bsearch_u64_range(S_KEYS, it->lo, it->hi, it->key)) {
        pthread_mutex_lock(&S_LOCK);
        if (S_F5_HITS_N < S_F5_HITS_CAP) {
            S_F5_HITS[S_F5_HITS_N++] = (F5Hit){it->key, it->x0, it->c1, it->c2, it->c3, it->a1, it->a2, it->a3};
        } else {
            atomic_store_explicit(&S_OVERFLOW, 1, memory_order_relaxed);
        }
        pthread_mutex_unlock(&S_LOCK);
    }
}

static inline void f5s_submit(F5SPipe *p1, uint32_t *h1, uint32_t *c1,
                              F5SPipe *p2, uint32_t *h2, uint32_t *c2,
                              uint64_t r0, uint64_t r1, int x0, int col1, int col2, int col3,
                              uint8_t a1, uint8_t a2, uint8_t a3) {
    uint64_t key;
    if (!f5_canon_last_key(r0, r1, &key)) {
        int cols[4], coefs[4], cnt = 0;
        cols[cnt] = x0; coefs[cnt] = 1; cnt++;
        if (col1 >= 0) { cols[cnt] = col1; coefs[cnt] = a1; cnt++; }
        if (col2 >= 0) { cols[cnt] = col2; coefs[cnt] = a2; cnt++; }
        if (col3 >= 0) { cols[cnt] = col3; coefs[cnt] = a3; cnt++; }
        record_word_working(cols, coefs, cnt, S_F5_MAX_W);
        return;
    }
    __builtin_prefetch(&S_DIR[key >> S_SHIFT], 0, 0);
    if (*c1 == S_PIPE_N) {
        F5SPipe it = p1[*h1];
        uint64_t b1 = it.key >> S_SHIFT;
        it.lo = S_DIR[b1];
        it.hi = S_DIR[b1 + 1U];
        if (it.lo < it.hi) {
            __builtin_prefetch(&S_KEYS[it.lo + ((it.hi - it.lo) >> 1)], 0, 0);
            if (*c2 == S_PIPE_N) f5s_stage2_finish(&p2[*h2]);
            else (*c2)++;
            p2[*h2] = it;
            *h2 = (*h2 + 1U) & S_PIPE_MASK;
        }
    } else {
        (*c1)++;
    }
    p1[*h1] = (F5SPipe){key, 0, 0, x0, col1, col2, col3, a1, a2, a3};
    *h1 = (*h1 + 1U) & S_PIPE_MASK;
}

static void *worker_f5_sprobe(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    F5SPipe p1[S_PIPE_N], p2[S_PIPE_N];
    uint32_t h1 = 0, c1_cnt = 0, h2 = 0, c2_cnt = 0;
    size_t work_idx = 0;
    int probe_exact_w = S_F5_SKIP_LEADER_I ? 6 : 7;
    for (int oi = 0; oi < NUM_ORBITS; oi++) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed) ||
            atomic_load_explicit(&S_OVERFLOW, memory_order_relaxed)) break;
        int x0 = ORB_START[oi];
        uint64_t x00 = F5_C0[x0][1], x01 = F5_C1[x0][1];
        for (int col1 = x0 + 1; col1 < N_COLS; col1++) {
            if ((work_idx++) % (size_t)a->nthreads != (size_t)a->tid) continue;
            if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed) ||
                atomic_load_explicit(&S_OVERFLOW, memory_order_relaxed)) break;
            for (int a1 = 1; a1 < 5; a1++) {
                uint64_t s1_0 = swar5_add(x00, F5_C0[col1][a1]);
                uint64_t s1_1 = swar5_add(x01, F5_C1[col1][a1]);
                for (int col2 = col1 + 1; col2 < N_COLS; col2++) {
                    for (int a2 = 1; a2 < 5; a2++) {
                        uint64_t s2_0 = swar5_add(s1_0, F5_C0[col2][a2]);
                        uint64_t s2_1 = swar5_add(s1_1, F5_C1[col2][a2]);
                        if (probe_exact_w == 6) {
                            f5s_submit(p1, &h1, &c1_cnt, p2, &h2, &c2_cnt,
                                       s2_0, s2_1, x0, col1, col2, -1, (uint8_t)a1, (uint8_t)a2, 0);
                        } else {
                            for (int col3 = col2 + 1; col3 < N_COLS; col3++) {
                                for (int a3 = 1; a3 < 5; a3++) {
                                    uint64_t r0 = swar5_add(s2_0, F5_C0[col3][a3]);
                                    uint64_t r1 = swar5_add(s2_1, F5_C1[col3][a3]);
                                    f5s_submit(p1, &h1, &c1_cnt, p2, &h2, &c2_cnt,
                                               r0, r1, x0, col1, col2, col3, (uint8_t)a1, (uint8_t)a2, (uint8_t)a3);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    uint32_t s1 = (c1_cnt == S_PIPE_N) ? h1 : 0U;
    for (uint32_t q = 0; q < c1_cnt; q++) {
        F5SPipe it = p1[(s1 + q) & S_PIPE_MASK];
        uint64_t b1 = it.key >> S_SHIFT;
        it.lo = S_DIR[b1]; it.hi = S_DIR[b1 + 1U];
        f5s_stage2_finish(&it);
    }
    uint32_t s2 = (c2_cnt == S_PIPE_N) ? h2 : 0U;
    for (uint32_t q = 0; q < c2_cnt; q++) f5s_stage2_finish(&p2[(s2 + q) & S_PIPE_MASK]);
    return NULL;
}

static int cmp_f5hit(const void *pa, const void *pb) {
    uint64_t a = ((const F5Hit *)pa)->key, b = ((const F5Hit *)pb)->key;
    return (a > b) - (a < b);
}

static void f5s_verify_key(uint64_t key, int i, int j, int k, int aj, int ak) {
    size_t lo = 0, hi = S_F5_HITS_N;
    while (lo < hi) {
        size_t mid = lo + ((hi - lo) >> 1);
        if (S_F5_HITS[mid].key < key) lo = mid + 1U;
        else hi = mid;
    }
    while (lo < S_F5_HITS_N && S_F5_HITS[lo].key == key) {
        F5Hit h = S_F5_HITS[lo];
        for (int sc = 1; sc < 5; sc++) {
            int cols[7], coefs[7], cnt = 0;
            cols[cnt] = h.x0; coefs[cnt] = 1; cnt++;
            if (h.c1 >= 0) { cols[cnt] = h.c1; coefs[cnt] = h.a1; cnt++; }
            if (h.c2 >= 0) { cols[cnt] = h.c2; coefs[cnt] = h.a2; cnt++; }
            if (h.c3 >= 0) { cols[cnt] = h.c3; coefs[cnt] = h.a3; cnt++; }
            cols[cnt] = i; coefs[cnt] = sc; cnt++;
            if (j >= 0) { cols[cnt] = j; coefs[cnt] = (aj * sc) % 5; cnt++; }
            if (k >= 0) { cols[cnt] = k; coefs[cnt] = (ak * sc) % 5; cnt++; }
            record_word_working(cols, coefs, cnt, S_F5_MAX_W);
        }
        lo++;
    }
}

static void *worker_f5_sverify(void *varg) {
    ThrArg *a = (ThrArg *)varg;
    for (int i = a->tid; i < N_COLS; i += a->nthreads) {
        if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) break;
        if (S_F5_SKIP_LEADER_I && IS_LEADER[i]) continue;
        uint64_t i0 = F5_C0[i][1], i1 = F5_C1[i][1], key;
        for (int j = i + 1; j < N_COLS; j++) {
            for (int aj = 1; aj < 5; aj++) {
                uint64_t s0 = swar5_add(i0, F5_C0[j][aj]);
                uint64_t s1 = swar5_add(i1, F5_C1[j][aj]);
                for (int k = j + 1; k < N_COLS; k++) {
                    for (int ak = 1; ak < 5; ak++) {
                        uint64_t r0 = swar5_add(s0, F5_C0[k][ak]);
                        uint64_t r1 = swar5_add(s1, F5_C1[k][ak]);
                        if (f5_canon_last_key(r0, r1, &key)) f5s_verify_key(key, i, j, k, aj, ak);
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_orb_sort_f5_stage(int target_w, int nthreads) {
    S_F5_MAX_W = target_w;
    S_F5_SKIP_LEADER_I = (target_w == 6) ? 1 : 0;
    uint64_t max_k = POW_P[K_PACK];
    unsigned bits = 1U;
    while (bits < 64U && (1ULL << bits) < max_k) bits++;
    unsigned dbits = (N_COLS > 350) ? 26U : 18U;
    S_SHIFT = (bits > dbits) ? (bits - dbits) : 0U;
    S_NBUCKETS = (uint32_t)((max_k >> S_SHIFT) + 2U);

    uint64_t *per_t_bkt[16];
    for (int t = 0; t < nthreads; t++) {
        per_t_bkt[t] = (uint64_t *)calloc((size_t)S_NBUCKETS, sizeof(uint64_t));
        if (!per_t_bkt[t]) fail_msg(2, "OOM f5 counts");
    }
    pthread_t th[16];
    F3SortArg args[16];
    for (int t = 0; t < nthreads; t++) args[t] = (F3SortArg){t, nthreads, per_t_bkt[t]};
    spawn_threads(th, nthreads, worker_f5_count, args, sizeof(F3SortArg));

    void *dptr = NULL;
    size_t dbytes = ((size_t)S_NBUCKETS + 16U) * sizeof(uint32_t);
    if (posix_memalign(&dptr, 2U * 1024U * 1024U, dbytes) != 0) fail_msg(2, "OOM S_DIR");
    S_DIR = (uint32_t *)dptr;
#ifdef MADV_HUGEPAGE
    (void)madvise(S_DIR, dbytes, MADV_HUGEPAGE);
#endif
    uint64_t total = 0;
    for (uint32_t b = 0; b < S_NBUCKETS; b++) {
        if (total > 0xFFFFFFFFULL) fail_msg(5, "total keys exceed uint32_t dir limit");
        S_DIR[b] = (uint32_t)total;
        for (int t = 0; t < nthreads; t++) {
            uint64_t c = per_t_bkt[t][b];
            if (total > 0xFFFFFFFFULL - c) fail_msg(5, "total keys exceed uint32_t dir limit");
            per_t_bkt[t][b] = total;
            total += c;
        }
    }
    if (total > 0xFFFFFFFFULL) fail_msg(5, "total keys exceed uint32_t dir limit");
    S_DIR[S_NBUCKETS] = (uint32_t)total;

    void *ptr = NULL;
    size_t kbytes = (size_t)(total + 16U) * sizeof(uint64_t);
    if (posix_memalign(&ptr, 2U * 1024U * 1024U, kbytes) != 0) fail_msg(2, "OOM S_KEYS");
    S_KEYS = (uint64_t *)ptr;
#ifdef MADV_HUGEPAGE
    (void)madvise(S_KEYS, kbytes, MADV_HUGEPAGE);
#endif

    spawn_threads(th, nthreads, worker_f5_scatter, args, sizeof(F3SortArg));
    for (int t = 0; t < nthreads; t++) free(per_t_bkt[t]);

    SortBktArg sba[16];
    for (int t = 0; t < nthreads; t++) sba[t] = (SortBktArg){t, nthreads, S_KEYS, S_DIR, S_NBUCKETS};
    spawn_threads(th, nthreads, worker_sort_buckets, sba, sizeof(SortBktArg));

    S_F5_HITS_CAP = 10000000;
    S_F5_HITS_N = 0;
    atomic_store_explicit(&S_OVERFLOW, 0, memory_order_relaxed);
    S_F5_HITS = (F5Hit *)malloc(S_F5_HITS_CAP * sizeof(F5Hit));
    if (!S_F5_HITS) fail_msg(2, "OOM S_F5_HITS");

    ThrArg ta[16];
    for (int t = 0; t < nthreads; t++) ta[t] = (ThrArg){t, nthreads};
    spawn_threads(th, nthreads, worker_f5_sprobe, ta, sizeof(ThrArg));
    if (atomic_load_explicit(&S_OVERFLOW, memory_order_relaxed)) fail_msg(5, "F5 sort hit buffer overflow (fail closed)");

    free(S_KEYS); S_KEYS = NULL;
    free(S_DIR); S_DIR = NULL;

    if (S_F5_HITS_N > 0) {
        if (S_F5_HITS_N > 1) qsort(S_F5_HITS, S_F5_HITS_N, sizeof(F5Hit), cmp_f5hit);
        spawn_threads(th, nthreads, worker_f5_sverify, ta, sizeof(ThrArg));
    }
    free(S_F5_HITS); S_F5_HITS = NULL;
}

static void run_orb_sort_f5_w67(int max_w, int nthreads) {
    run_orb_sort_w5(5, nthreads);
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
    run_case2_leaders4_sort(max_w);
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed)) return;
    run_orb_sort_f5_stage(6, nthreads);
    if (atomic_load_explicit(&STOP_FLAG, memory_order_relaxed) || max_w <= 6) return;
    run_orb_sort_f5_stage(7, nthreads);
}

/* ------------------------------------------------------------------------- */
/* Job parsing, DFS orbit partition, and main                                */
/* ------------------------------------------------------------------------- */

typedef struct { int size; int *pts; } Orbit;

static int cmp_orbit_desc(const void *pa, const void *pb) {
    const Orbit *a = (const Orbit *)pa, *b = (const Orbit *)pb;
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
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--stop-first") == 0) STOP_ON_FIRST = 1;
        else if (strcmp(argv[i], "--check-triorth") == 0) do_triorth = 1;
        else fail_msg(2, "unknown CLI flag");
    }
    if (nthreads < 1 || nthreads > 16) fail_msg(2, "threads must be 1..16");

    FILE *f = fopen(job_path, "r");
    if (!f) fail_msg(2, "cannot open job file");
    char kind[16];
    if (fscanf(f, "%15s", kind) != 1) fail_msg(2, "empty job file");

    int *s_cols = NULL, *keep_orig = NULL, *full_to_k = NULL;
    uint8_t *g0_unsorted = NULL, *g1_unsorted = NULL;

    if (strcmp(kind, "RM") == 0) {
        IS_RM = 1;
        if (fscanf(f, "%d %d %d", &P, &M_DIM, &R_DEG) != 3) fail_msg(2, "bad RM header");
        if (P != 3 && P != 5 && P != 7) fail_msg(2, "unsupported prime p");
        for (int x = 1; x < P; x++) INV_P[x] = modinv(x, P);
        char stag[16];
        if (fscanf(f, "%15s %d", stag, &K_PUNC) != 2 || strcmp(stag, "S") != 0) fail_msg(2, "missing S");
        uint8_t *H = build_rm_revdeg(P, M_DIM, R_DEG, &DIM_H, &N_FULL);
        if (N_FULL > MAX_N) fail_msg(2, "N_FULL exceeds MAX_N");
        if (K_PUNC < 1 || K_PUNC >= DIM_H || K_PUNC >= N_FULL) fail_msg(2, "invalid k");
        if (do_triorth) check_triorthogonality(H, DIM_H, N_FULL, P, nthreads);

        s_cols = (int *)malloc((size_t)K_PUNC * sizeof(int));
        uint8_t *in_s = (uint8_t *)calloc((size_t)N_FULL, 1);
        if (!s_cols || !in_s) fail_msg(2, "OOM S");
        for (int i = 0; i < K_PUNC; i++) {
            int c1;
            if (fscanf(f, "%d", &c1) != 1) fail_msg(2, "truncated S");
            if (c1 < 1 || c1 > N_FULL || in_s[c1 - 1]) fail_msg(2, "invalid/duplicate column in S");
            s_cols[i] = c1 - 1;
            in_s[c1 - 1] = 1;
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
                full_to_k[c] = ki++;
            } else {
                full_to_k[c] = -1;
            }
        }
        free(in_s);

        g1_unsorted = (uint8_t *)malloc((size_t)K_PUNC * (size_t)N_COLS);
        g0_unsorted = (uint8_t *)malloc((size_t)RHO * (size_t)N_COLS);
        if (!g1_unsorted || !g0_unsorted) fail_msg(2, "OOM G0/G1");
        shorten_left_kernel(H, DIM_H, N_FULL, s_cols, K_PUNC, keep_orig, N_COLS, P, g1_unsorted, g0_unsorted);
        free(H);

        /* Convert G0 to backward-pivot RREF (distinct row basis from engine_hash!) */
        int piv_tmp[MAX_RHO];
        int rk0 = rref_backward(g0_unsorted, RHO, N_COLS, P, piv_tmp);
        if (rk0 != RHO) fail_msg(4, "G0 is rank-deficient");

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

    int *perm_ord = (int *)malloc((size_t)N_COLS * sizeof(int));
    if (!perm_ord) fail_msg(2, "OOM perm_ord");
    for (int c = 0; c < N_COLS; c++) perm_ord[c] = c;

    char gtag[16];
    if (fscanf(f, "%15s", gtag) == 1) {
        if (strcmp(gtag, "G") != 0) fail_msg(2, "unexpected trailing token (expected G)");
        if (fscanf(f, "%d", &NUM_GENS) != 1 || NUM_GENS < 1 || NUM_GENS > 64) fail_msg(2, "bad G count");

        uint8_t *g0_bwd = (uint8_t *)malloc((size_t)RHO * (size_t)N_COLS);
        int piv_cols[MAX_RHO];
        if (!g0_bwd) fail_msg(2, "OOM g0_bwd");
        memcpy(g0_bwd, g0_unsorted, (size_t)RHO * (size_t)N_COLS);
        int rk_g0 = rref_backward(g0_bwd, RHO, N_COLS, P, piv_cols);
        if (IS_RM && rk_g0 != RHO) fail_msg(4, "G0 rank-deficient");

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
                        if (fscanf(f, "%d", &A[i][j]) != 1) fail_msg(2, "truncated AFF A");
                        A[i][j] %= P; if (A[i][j] < 0) A[i][j] += P;
                    }
                }
                for (int i = 0; i < M_DIM; i++) {
                    if (fscanf(f, "%d", &b[i]) != 1) fail_msg(2, "truncated AFF b");
                    b[i] %= P; if (b[i] < 0) b[i] += P;
                }
                int pows[16]; pows[0] = 1;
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
                    if (v < 0 || v >= N_FULL) fail_msg(4, "PERM out of range");
                    full_perm[i] = v;
                }
            } else {
                fail_msg(2, "generator type must be AFF or PERM");
            }

            for (int i = 0; i < N_FULL; i++) {
                int y = full_perm[i];
                if (y < 0 || y >= N_FULL || seen[y]) fail_msg(4, "generator is not a bijection");
                seen[y] = 1;
            }
            free(seen);

            int *pk = (int *)malloc((size_t)N_COLS * sizeof(int));
            if (!pk) fail_msg(2, "OOM pk");
            if (IS_RM) {
                for (int i = 0; i < K_PUNC; i++) {
                    if (full_to_k[full_perm[s_cols[i]]] != -1) fail_msg(4, "generator does NOT map S -> S");
                }
                for (int c = 0; c < N_COLS; c++) {
                    int y = full_to_k[full_perm[keep_orig[c]]];
                    if (y < 0) fail_msg(4, "generator does NOT map K -> K");
                    pk[c] = y;
                }
            } else {
                for (int c = 0; c < N_COLS; c++) pk[c] = full_perm[c];
            }
            free(full_perm);

            verify_rowspace_invariance_bwd(g0_unsorted, g0_bwd, piv_cols, rk_g0, RHO, N_COLS, P, pk, g);
            gen_perms_k[g] = pk;
        }
        free(g0_bwd);

        /* Compute G-orbits on K by iterative DFS and verify complete disjoint coverage */
        uint8_t *vis = (uint8_t *)calloc((size_t)N_COLS, 1);
        int *stk = (int *)malloc((size_t)N_COLS * sizeof(int));
        int *cur_orb = (int *)malloc((size_t)N_COLS * sizeof(int));
        Orbit *orbs = (Orbit *)malloc((size_t)N_COLS * sizeof(Orbit));
        if (!vis || !stk || !cur_orb || !orbs) fail_msg(2, "OOM orbits");
        int norb = 0, total_cov = 0;
        for (int s = 0; s < N_COLS; s++) {
            if (vis[s]) continue;
            int sp = 0, osz = 0;
            stk[sp++] = s;
            vis[s] = 1;
            while (sp > 0) {
                int u = stk[--sp];
                cur_orb[osz++] = u;
                for (int g = 0; g < NUM_GENS; g++) {
                    int v = gen_perms_k[g][u];
                    if (!vis[v]) { vis[v] = 1; stk[sp++] = v; }
                }
            }
            orbs[norb].size = osz;
            orbs[norb].pts = (int *)malloc((size_t)osz * sizeof(int));
            if (!orbs[norb].pts) fail_msg(2, "OOM orb pts");
            memcpy(orbs[norb].pts, cur_orb, (size_t)osz * sizeof(int));
            for (int a = 1; a < osz; a++) {
                int tv = orbs[norb].pts[a], j = a - 1;
                while (j >= 0 && orbs[norb].pts[j] > tv) { orbs[norb].pts[j + 1] = orbs[norb].pts[j]; j--; }
                orbs[norb].pts[j + 1] = tv;
            }
            total_cov += osz;
            norb++;
        }
        if (total_cov != N_COLS) fail_msg(4, "orbit coverage mismatch");
        qsort(orbs, (size_t)norb, sizeof(Orbit), cmp_orbit_desc);

        NUM_ORBITS = norb;
        memset(IS_LEADER, 0, sizeof(IS_LEADER));
        int cur = 0;
        for (int oi = 0; oi < norb; oi++) {
            ORB_START[oi] = cur;
            ORB_SIZE[oi] = orbs[oi].size;
            IS_LEADER[cur] = 1;
            for (int t = 0; t < orbs[oi].size; t++) perm_ord[cur++] = orbs[oi].pts[t];
            free(orbs[oi].pts);
        }
        free(orbs); free(vis); free(stk); free(cur_orb);
        for (int g = 0; g < NUM_GENS; g++) free(gen_perms_k[g]);
        free(gen_perms_k);
        printf("GROUP gens=%d orbits=%d covered=%d\n", NUM_GENS, NUM_ORBITS, cur);
    }
    fclose(f);

    G0_RAW = (uint8_t *)malloc((size_t)RHO * (size_t)N_COLS);
    COL_BYTE = (uint8_t *)malloc((size_t)N_COLS * (size_t)RHO);
    if (!G0_RAW || !COL_BYTE) fail_msg(2, "OOM G0_RAW");
    for (int r = 0; r < RHO; r++) {
        for (int c = 0; c < N_COLS; c++) {
            uint8_t val = g0_unsorted[(size_t)r * (size_t)N_COLS + (size_t)perm_ord[c]];
            G0_RAW[(size_t)r * (size_t)N_COLS + (size_t)c] = val;
            COL_BYTE[(size_t)c * (size_t)RHO + (size_t)r] = val;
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

    init_pack_tables();
    /* Deterministic invertible row-mixing of G0_RAW for trailing-digit exact-key packing.
     * Each elementary row operation R[i] += R[j] (mod P) is unimodular (det = 1), so ker(G0_MIX) == ker(G0_RAW)
     * identically while eliminating unit-pivot sparsity when RHO > K_PACK. Final words are still verified
     * directly against the unmixed G0_RAW inside record_word_working(). */
    uint8_t *g0_mix = (uint8_t *)malloc((size_t)RHO * (size_t)N_COLS);
    if (!g0_mix) fail_msg(2, "OOM g0_mix");
    memcpy(g0_mix, G0_RAW, (size_t)RHO * (size_t)N_COLS);
    if (RHO > 1) {
        for (int pass = 0; pass < 4; pass++) {
            for (int r = 1; r < RHO; r++) {
                uint8_t *dst = g0_mix + (size_t)r * (size_t)N_COLS;
                const uint8_t *src = g0_mix + (size_t)(r - 1) * (size_t)N_COLS;
                for (int c = 0; c < N_COLS; c++) {
                    int v = (int)dst[c] + (int)src[c];
                    if (v >= P) v -= P;
                    dst[c] = (uint8_t)v;
                }
            }
            for (int r = RHO - 2; r >= 0; r--) {
                uint8_t *dst = g0_mix + (size_t)r * (size_t)N_COLS;
                const uint8_t *src = g0_mix + (size_t)(r + 1) * (size_t)N_COLS;
                for (int c = 0; c < N_COLS; c++) {
                    int v = (int)dst[c] + (int)src[c];
                    if (v >= P) v -= P;
                    dst[c] = (uint8_t)v;
                }
            }
        }
    }
    for (int r = 0; r < RHO; r++) {
        for (int c = 0; c < N_COLS; c++) {
            int val = g0_mix[(size_t)r * (size_t)N_COLS + (size_t)c];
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
    free(g0_mix);

    if (NUM_GENS == 0) {
        pthread_t th;
        spawn_threads(&th, 1, worker_full_sort, &max_w, sizeof(int));
    } else {
        if (max_w <= 5) {
            run_orb_sort_w5(max_w, nthreads);
        } else if (max_w == 6 && P == 3) {
            run_orb_sort_f3_w6(nthreads);
        } else if ((max_w == 6 || max_w == 7) && P == 5 && RHO <= 32) {
            run_orb_sort_f5_w67(max_w, nthreads);
        } else {
            pthread_t th;
            spawn_threads(&th, 1, worker_full_sort, &max_w, sizeof(int));
        }
    }

    if (atomic_load_explicit(&WORDS_OVERFLOW, memory_order_relaxed)) {
        fail_msg(5, "word storage buffer overflow (fail closed)");
    }

    if (WORDS_N > 1) qsort(WORDS, WORDS_N, sizeof(Word), cmp_word);
    size_t uniq = 0;
    for (size_t i = 0; i < WORDS_N; i++) {
        if (uniq == 0 || cmp_word(&WORDS[i], &WORDS[uniq - 1]) != 0) WORDS[uniq++] = WORDS[i];
    }
    WORDS_N = uniq;

    uint64_t counts[MAX_W_LIM + 1] = {0};
    int min_w_found = 0;
    for (size_t i = 0; i < WORDS_N; i++) {
        counts[WORDS[i].wt] += (uint64_t)(P - 1);
        if (min_w_found == 0 || WORDS[i].wt < min_w_found) min_w_found = WORDS[i].wt;
    }

    if (NUM_GENS == 0) {
        for (int w = 1; w <= max_w; w++) printf("A %d %" PRIu64 "\n", w, counts[w]);
    } else {
        printf("ORBIT_CERT max_w=%d orbits=%d found_canonical=%zu zero_below_or_eq=%d min_w_found=%d\n",
               max_w, NUM_ORBITS, WORDS_N, (WORDS_N == 0) ? 1 : 0, min_w_found);
    }
    for (size_t i = 0; i < WORDS_N; i++) {
        printf("W %d", WORDS[i].wt);
        for (int j = 0; j < WORDS[i].wt; j++) printf(" %d:%d", WORDS[i].cols[j], WORDS[i].coefs[j]);
        if (IS_RM) printf(" logical_nz=%d", WORDS[i].logical_nz);
        printf("\n");
    }
    printf("RESULT ok\n");
    fflush(stdout);

    free(G0_RAW); free(G1_RAW); free(COL_BYTE); free(WORDS);
    return 0;
}
