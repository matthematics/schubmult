/*
 * Exhaustively compute u(n) = max_{w in S_n} S_w(1, ..., 1), the maximal principal
 * specialization of a Schubert polynomial (OEIS A284661), and list every maximizer.
 *
 * Build and run from the repository root:
 *
 *     mkdir -p build
 *     gcc -O3 -march=native -fopenmp -o build/max_principal_specialization \
 *         examples/max_principal_specialization.c
 *     build/max_principal_specialization 12
 *     OMP_NUM_THREADS=8 build/max_principal_specialization 13 --mem-gb 8
 *     build/max_principal_specialization 6 --all      # S_w(1^6) for every w in S_6
 *
 * The answer for n goes to stdout; the values u(k), k < n, found along the way and
 * timings go to stderr.  Maximizers are printed in one-line notation, with the block
 * sizes of the layered ones (Merzon--Smirnov conjectured that a layered permutation
 * always attains u(n); Anderson--Panova--Petrov, arXiv:2603.20104, found the first
 * counterexample at n = 17).
 *
 * Method.  Reading a reduced pipe dream of w from its first row gives w = c v with c a
 * decreasing product of simple reflections and v fixing 1, so S_w(1^n) is a sum of
 * values S_{v'}(1^{n-1}) over v' in S_{n-1}.  Rewritten for u = w^{-1} (which has the
 * same specialization): let p be the position of 1 in u.  Choose disjoint intervals
 * [a, e] of positions after p with u(e) < u(i) for a <= i < e, rotate each interval so
 * that u(e) moves to its front, delete the 1, and standardize.  The specialization of
 * u is the sum of the specializations of the resulting permutations in S_{n-1}.  On
 * Lehmer codes the rotation is the local edit (c_a, ..., c_e) -> (c_e, c_a - 1, ...,
 * c_{e-1} - 1), and deleting the 1 lowers c_q by one for q < p, so the lexicographic
 * rank of each child is computed incrementally from the code of u.
 *
 * Values for S_k, k <= K, are kept in tables indexed by lexicographic rank, where K is
 * the largest k < n whose tables fit in the memory budget.  Levels above K are
 * streamed without storage and pruned: only u <= u^{-1} (lexicographically) is
 * evaluated, using S_u(1) = S_{u^{-1}}(1), and u is skipped when (number of children)
 * * u(k-1) is below the best value seen (two levels above K, also when the sum over
 * children of (number of grandchildren) * u(k-2) is).  The best value is seeded with
 * the maximum over layered permutations; the skip tests are strict, so every maximizer
 * is evaluated.
 */

#define _GNU_SOURCE
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define MAXN 16  /* Values are 64-bit (overflow is detected); u(17) exceeds 2^64. */
#define MAXREPORT 4096
#define ALL_MAXN 10

typedef unsigned __int128 u128;

static uint64_t F[MAXN + 1];
static uint64_t U[MAXN + 1];
static int Kstore;
static const uint64_t *Tstore;
static _Atomic uint64_t g_best;

typedef struct {
    uint64_t best;
    uint64_t count;
    int nlist;
    uint8_t (*list)[MAXN];
} rec_t;

static double now(void) {
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return (double)clock() / CLOCKS_PER_SEC;
#endif
}

static int nthreads(void) {
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

static int thread_id(void) {
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

static void die(const char *msg) {
    fprintf(stderr, "error: %s\n", msg);
    exit(1);
}

static void *xmalloc(size_t size) {
    void *ptr = malloc(size);
    if (!ptr) die("out of memory");
    return ptr;
}

static void code_from(const uint8_t *u, uint8_t *c, int k, int start) {
    for (int i = start; i < k; i++) {
        int s = 0;
        for (int j = i + 1; j < k; j++) s += u[j] < u[i];
        c[i] = (uint8_t)s;
    }
}

static uint64_t rank_of(const uint8_t *c, int k) {
    uint64_t r = 0;
    for (int i = 0; i < k; i++) r += (uint64_t)c[i] * F[k - 1 - i];
    return r;
}

static int position_of_one(const uint8_t *u) {
    int p = 0;
    while (u[p] != 0) p++;
    return p;
}

static void suffix_minima(const uint8_t *u, int k, int from, uint8_t *sm) {
    sm[k] = UINT8_MAX;
    for (int i = k - 1; i >= from; i--) sm[i] = u[i] < sm[i + 1] ? u[i] : sm[i + 1];
}

typedef struct {
    int k;
    const uint8_t *u;
    const uint64_t *T;
    /* Rank contributions in S_{k-1}: an interval [a, e] contributes c_e * F[k-1-a]
     * plus shift[j] for a <= j < e; an unmoved tail position i contributes keep[i]. */
    uint64_t keep[MAXN];
    uint64_t shift[MAXN];
    uint8_t c[MAXN];
    uint8_t sm[MAXN + 1];
} fctx;

static uint64_t fast_dfs(const fctx *x, int i, uint64_t acc) {
    const int k = x->k;
    if (i >= k) return x->T[acc];
    uint64_t total = fast_dfs(x, i + 1, acc + x->keep[i]);
    uint8_t m = x->u[i];
    uint64_t run = x->shift[i];
    for (int e = i + 1; e < k; e++) {
        if (x->sm[e] > m) break;
        if (x->u[e] < m) {
            uint64_t r = fast_dfs(x, e + 1, acc + (uint64_t)x->c[e] * F[k - 1 - i] + run);
            if (__builtin_add_overflow(total, r, &total)) die("64-bit overflow");
            m = x->u[e];
        }
        run += x->shift[e];
    }
    return total;
}

/* S_u(1) for u in S_k from the table T of S_{k-1}; c is the Lehmer code of u. */
static uint64_t fast_eval(const uint8_t *u, const uint8_t *c, int k, const uint64_t *T) {
    if (k == 1) return 1;
    fctx x;
    x.k = k;
    x.u = u;
    x.T = T;
    memcpy(x.c, c, (size_t)k);
    int p = position_of_one(u);
    uint64_t acc = 0;
    for (int q = 0; q < p; q++) acc += (uint64_t)(c[q] - 1) * F[k - 2 - q];
    for (int i = p + 1; i < k; i++) {
        x.keep[i] = (uint64_t)c[i] * F[k - 1 - i];
        /* Wraps when c_i = 0, but such a j never lies inside a valid interval. */
        x.shift[i] = i <= k - 2 ? (uint64_t)c[i] * F[k - 2 - i] - F[k - 2 - i] : 0;
    }
    suffix_minima(u, k, p + 1, x.sm);
    return fast_dfs(&x, p + 1, acc);
}

static uint64_t count_children(const uint8_t *u, int k) {
    int p = position_of_one(u);
    uint64_t cnt[MAXN + 1];
    uint8_t sm[MAXN + 1];
    suffix_minima(u, k, p + 1, sm);
    cnt[k] = 1;
    for (int i = k - 1; i > p; i--) {
        uint64_t s = cnt[i + 1];
        uint8_t m = u[i];
        for (int e = i + 1; e < k && sm[e] < m; e++) {
            if (u[e] < m) {
                s += cnt[e + 1];
                m = u[e];
            }
        }
        cnt[i] = s;
    }
    return cnt[p + 1];
}

typedef void (*child_cb)(const uint8_t *v, int k1, void *ctx);

static void children_dfs(const uint8_t *u, const uint8_t *sm, int k, int i, uint8_t *out, int len, child_cb cb, void *ctx) {
    if (i >= k) {
        cb(out, k - 1, ctx);
        return;
    }
    out[len] = u[i] - 1;
    children_dfs(u, sm, k, i + 1, out, len + 1, cb, ctx);
    uint8_t m = u[i];
    for (int e = i + 1; e < k && sm[e] < m; e++) {
        if (u[e] < m) {
            out[len] = u[e] - 1;
            for (int j = i; j < e; j++) out[len + 1 + j - i] = u[j] - 1;
            children_dfs(u, sm, k, e + 1, out, len + e - i + 1, cb, ctx);
            m = u[e];
        }
    }
}

static void for_each_child(const uint8_t *u, int k, child_cb cb, void *ctx) {
    uint8_t out[MAXN + 1], sm[MAXN + 1];
    int p = position_of_one(u);
    for (int q = 0; q < p; q++) out[q] = u[q] - 1;
    suffix_minima(u, k, p + 1, sm);
    children_dfs(u, sm, k, p + 1, out, p, cb, ctx);
}

static uint64_t exact_eval(const uint8_t *u, int k);

static void add_exact(const uint8_t *v, int k1, void *ctx) {
    uint64_t *sum = ctx;
    if (__builtin_add_overflow(*sum, exact_eval(v, k1), sum)) die("64-bit overflow");
}

/* S_u(1) for u in S_k, k >= Kstore, by recursion down to the stored table. */
static uint64_t exact_eval(const uint8_t *u, int k) {
    uint8_t c[MAXN];
    if (k == 1) return 1;
    if (k == Kstore) {
        code_from(u, c, k, 0);
        return Tstore[rank_of(c, k)];
    }
    if (k == Kstore + 1) {
        code_from(u, c, k, 0);
        return fast_eval(u, c, k, Tstore);
    }
    uint64_t sum = 0;
    for_each_child(u, k, add_exact, &sum);
    return sum;
}

typedef struct {
    u128 sum;
    uint64_t unit;
    uint64_t cap;
} bound_ctx;

static void add_bound(const uint8_t *v, int k1, void *ctx) {
    bound_ctx *b = ctx;
    u128 t = (u128)count_children(v, k1) * b->unit;
    b->sum += t < b->cap ? t : b->cap;
}

static int le_inverse(const uint8_t *u, int k) {
    uint8_t inv[MAXN];
    for (int i = 0; i < k; i++) inv[u[i]] = (uint8_t)i;
    for (int i = 0; i < k; i++) {
        if (u[i] != inv[i]) return u[i] < inv[i];
    }
    return 1;
}

static int is_involution(const uint8_t *u, int k) {
    for (int i = 0; i < k; i++) {
        if (u[u[i]] != i) return 0;
    }
    return 1;
}

static void inverse(const uint8_t *u, uint8_t *inv, int k) {
    for (int i = 0; i < k; i++) inv[u[i]] = (uint8_t)i;
}

static void raise_best(uint64_t v) {
    uint64_t cur = atomic_load_explicit(&g_best, memory_order_relaxed);
    while (v > cur && !atomic_compare_exchange_weak_explicit(&g_best, &cur, v, memory_order_relaxed, memory_order_relaxed)) {
    }
}

static void record(rec_t *r, const uint8_t *u, int k, uint64_t val, uint64_t mult) {
    if (val > r->best) {
        r->best = val;
        r->count = 0;
        r->nlist = 0;
    }
    if (val == r->best) {
        r->count += mult;
        if (r->nlist < MAXREPORT) memcpy(r->list[r->nlist++], u, (size_t)k);
    }
}

static int next_perm_suffix(uint8_t *u, int from, int k, int *changed) {
    int i = k - 2;
    while (i >= from && u[i] > u[i + 1]) i--;
    if (i < from) return 0;
    int j = k - 1;
    while (u[j] < u[i]) j--;
    uint8_t t = u[i];
    u[i] = u[j];
    u[j] = t;
    for (int a = i + 1, b = k - 1; a < b; a++, b--) {
        t = u[a];
        u[a] = u[b];
        u[b] = t;
    }
    *changed = i;
    return 1;
}

/* Chunks fix the first L entries, so the permutations in a chunk have consecutive ranks. */
static int prefix_len(int k) { return k >= 4 ? 3 : k - 1; }

static uint64_t chunk_count(int k, int L) {
    uint64_t c = 1;
    for (int i = 0; i < L; i++) c *= (uint64_t)(k - i);
    return c;
}

static void chunk_first(int k, int L, uint64_t ci, uint8_t *u) {
    uint8_t avail[MAXN];
    int na = k;
    for (int i = 0; i < k; i++) avail[i] = (uint8_t)i;
    uint64_t radix = chunk_count(k, L);
    for (int i = 0; i < L; i++) {
        radix /= (uint64_t)(k - i);
        int d = (int)(ci / radix);
        ci %= radix;
        u[i] = avail[d];
        memmove(avail + d, avail + d + 1, (size_t)(na - d - 1));
        na--;
    }
    for (int i = L; i < k; i++) u[i] = avail[i - L];
}

static rec_t *new_records(void) {
    int nt = nthreads();
    rec_t *recs = xmalloc(sizeof(rec_t) * (size_t)nt);
    for (int t = 0; t < nt; t++) {
        memset(&recs[t], 0, sizeof(rec_t));
        recs[t].list = xmalloc(sizeof(*recs[t].list) * MAXREPORT);
    }
    return recs;
}

static void free_records(rec_t *recs) {
    for (int t = 0; t < nthreads(); t++) free(recs[t].list);
    free(recs);
}

static uint64_t *build_table(int k, const uint64_t *Tprev, rec_t *recs) {
    uint64_t *T = xmalloc(sizeof(uint64_t) * F[k]);
    int L = prefix_len(k);
    int64_t nchunks = (int64_t)chunk_count(k, L);
#pragma omp parallel for schedule(dynamic, 1)
    for (int64_t ci = 0; ci < nchunks; ci++) {
        rec_t *r = &recs[thread_id()];
        uint8_t u[MAXN], c[MAXN];
        chunk_first(k, L, (uint64_t)ci, u);
        code_from(u, c, k, 0);
        uint64_t rank = rank_of(c, k);
        int changed;
        do {
            uint64_t val = fast_eval(u, c, k, Tprev);
            T[rank++] = val;
            record(r, u, k, val, 1);
            if (!next_perm_suffix(u, L, k, &changed)) break;
            code_from(u, c, k, changed);
        } while (1);
    }
    return T;
}

static uint64_t layered_max(int k) {
    uint64_t best = 0;
    for (uint64_t mask = 0; mask < ((uint64_t)1 << (k - 1)); mask++) {
        uint8_t u[MAXN];
        int start = 0;
        for (int i = 0; i < k; i++) {
            if (i == k - 1 || (mask >> i & 1)) {
                for (int j = start; j <= i; j++) u[j] = (uint8_t)(start + i - j);
                start = i + 1;
            }
        }
        uint64_t v = exact_eval(u, k);
        if (v > best) best = v;
    }
    return best;
}

static void stream_level(int k, rec_t *recs, uint64_t stats[2]) {
    int depth = k - Kstore;
    atomic_store(&g_best, layered_max(k));
    int L = prefix_len(k);
    int64_t nchunks = (int64_t)chunk_count(k, L);
    uint64_t passed = 0, evaluated = 0;
    _Atomic int64_t done = 0;
    double t0 = now();
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : passed, evaluated)
    for (int64_t ci = 0; ci < nchunks; ci++) {
        rec_t *r = &recs[thread_id()];
        uint8_t u[MAXN], c[MAXN];
        chunk_first(k, L, (uint64_t)ci, u);
        code_from(u, c, k, 0);
        int changed;
        do {
            if (le_inverse(u, k)) {
                uint64_t best = atomic_load_explicit(&g_best, memory_order_relaxed);
                if ((u128)count_children(u, k) * U[k - 1] >= best) {
                    passed++;
                    int keep = 1;
                    if (depth >= 2) {
                        bound_ctx b = {0, U[k - 2], U[k - 1]};
                        for_each_child(u, k, add_bound, &b);
                        keep = b.sum >= best;
                    }
                    if (keep) {
                        uint64_t val = depth == 1 ? fast_eval(u, c, k, Tstore) : exact_eval(u, k);
                        evaluated++;
                        record(r, u, k, val, is_involution(u, k) ? 1 : 2);
                        raise_best(val);
                    }
                }
            }
            if (!next_perm_suffix(u, L, k, &changed)) break;
            code_from(u, c, k, changed);
        } while (1);
        int64_t d = atomic_fetch_add(&done, 1) + 1;
        if (k >= 14 && d * 20 / nchunks != (d - 1) * 20 / nchunks) {
            fprintf(stderr, "  S_%d: %3d%% after %.0fs, best so far %llu\n", k, (int)(d * 100 / nchunks), now() - t0,
                    (unsigned long long)atomic_load(&g_best));
        }
    }
    stats[0] = passed;
    stats[1] = evaluated;
}

static int cmp_perm(const void *a, const void *b) { return memcmp(a, b, MAXN); }

static void print_perm(FILE *out, const uint8_t *u, int k) {
    for (int i = 0; i < k; i++) fprintf(out, i ? " %d" : "%d", u[i] + 1);
    int blocks[MAXN], nb = 0;
    for (int s = 0; s < k;) {
        int e = u[s];
        if (e < s) return;
        for (int j = s; j <= e; j++) {
            if (u[j] != e - (j - s)) return;
        }
        blocks[nb++] = e - s + 1;
        s = e + 1;
    }
    fprintf(out, "   [layered (");
    for (int i = 0; i < nb; i++) fprintf(out, i ? ",%d" : "%d", blocks[i]);
    fprintf(out, ")]");
}

/* Merge the per-thread records into U[k]; print the maximizers when out is non-NULL. */
static void report(int k, rec_t *recs, int with_inverses, FILE *out) {
    int nt = nthreads();
    uint64_t best = 0, count = 0;
    for (int t = 0; t < nt; t++) {
        if (recs[t].best > best) best = recs[t].best;
    }
    size_t cap = 0;
    for (int t = 0; t < nt; t++) {
        if (recs[t].best == best) {
            count += recs[t].count;
            cap += (size_t)recs[t].nlist * (with_inverses ? 2 : 1);
        }
    }
    U[k] = best;
    if (!out) return;
    uint8_t (*all)[MAXN] = xmalloc(sizeof(*all) * (cap ? cap : 1));
    size_t m = 0;
    for (int t = 0; t < nt; t++) {
        if (recs[t].best != best) continue;
        for (int i = 0; i < recs[t].nlist; i++) {
            memset(all[m], 0, MAXN);
            memcpy(all[m++], recs[t].list[i], (size_t)k);
            if (with_inverses) {
                memset(all[m], 0, MAXN);
                inverse(recs[t].list[i], all[m++], k);
            }
        }
    }
    qsort(all, m, sizeof(*all), cmp_perm);
    size_t uniq = 0;
    for (size_t i = 0; i < m; i++) {
        if (uniq == 0 || memcmp(all[i], all[uniq - 1], MAXN)) memcpy(all[uniq++], all[i], MAXN);
    }
    fprintf(out, "u(%d) = %llu\n", k, (unsigned long long)best);
    fprintf(out, "maximizers: %llu%s\n", (unsigned long long)count, uniq < count ? " (listing a subset)" : "");
    for (size_t i = 0; i < uniq; i++) {
        fprintf(out, "  ");
        print_perm(out, all[i], k);
        fprintf(out, "\n");
    }
    free(all);
}

static void reset_records(rec_t *recs) {
    for (int t = 0; t < nthreads(); t++) {
        recs[t].best = 0;
        recs[t].count = 0;
        recs[t].nlist = 0;
    }
}

static void usage(const char *prog) {
    fprintf(stderr,
            "usage: %s n [--mem-gb G] [--all]\n"
            "  n          compute u(n) = max_{w in S_n} S_w(1^n), 1 <= n <= %d\n"
            "  --mem-gb G memory budget for the stored tables (default: half of RAM)\n"
            "  --all      also print S_w(1^n) for every w in S_n (n <= %d)\n"
            "Threads: set OMP_NUM_THREADS.\n",
            prog, MAXN, ALL_MAXN);
    exit(2);
}

int main(int argc, char **argv) {
    int n = 0, all = 0;
    double mem_gb = -1;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--all")) {
            all = 1;
        } else if (!strcmp(argv[i], "--mem-gb") && i + 1 < argc) {
            mem_gb = atof(argv[++i]);
            if (mem_gb <= 0) usage(argv[0]);
        } else if (!n) {
            char *end;
            long v = strtol(argv[i], &end, 10);
            if (*end || v < 1 || v > MAXN) usage(argv[0]);
            n = (int)v;
        } else {
            usage(argv[0]);
        }
    }
    if (!n) usage(argv[0]);
    if (all && n > ALL_MAXN) usage(argv[0]);

    F[0] = 1;
    for (int i = 1; i <= MAXN; i++) F[i] = F[i - 1] * (uint64_t)i;
    double budget = mem_gb > 0 ? mem_gb * 1e9 : 0.5 * (double)sysconf(_SC_PHYS_PAGES) * (double)sysconf(_SC_PAGE_SIZE);

    int K = 1;
    for (int k = 2; k <= (all ? n : n - 1); k++) {
        if ((double)(F[k] + F[k - 1]) * sizeof(uint64_t) > budget) {
            if (all) die("--all needs the full table of S_n; raise --mem-gb");
            break;
        }
        K = k;
    }
    if (K >= n)
        fprintf(stderr, "%d threads; tables for S_1..S_%d\n", nthreads(), K);
    else
        fprintf(stderr, "%d threads; tables for S_1..S_%d, streaming S_%d..S_%d\n", nthreads(), K, K + 1, n);

    if (n == 1) {
        printf("u(1) = 1\nmaximizers: 1\n  1   [layered (1)]\n");
        if (all) printf("all values:\n1  1\n");
        return 0;
    }
    rec_t *recs = new_records();
    static uint64_t T1[1] = {1};
    uint64_t *T = T1;
    U[1] = 1;
    for (int k = 2; k <= K; k++) {
        double t0 = now();
        reset_records(recs);
        uint64_t *Tk = build_table(k, T, recs);
        if (T != T1) free(T);
        T = Tk;
        report(k, recs, 0, k == n ? stdout : NULL);
        fprintf(stderr, "u(%d) = %llu   [table, %.2fs]\n", k, (unsigned long long)U[k], now() - t0);
    }
    Kstore = K;
    Tstore = T;
    for (int k = K + 1; k <= n; k++) {
        double t0 = now();
        uint64_t stats[2];
        reset_records(recs);
        stream_level(k, recs, stats);
        report(k, recs, 1, k == n ? stdout : NULL);
        fprintf(stderr, "u(%d) = %llu   [streamed, %.2fs; of %llu permutations, %llu passed the count bound, %llu evaluated]\n", k,
                (unsigned long long)U[k], now() - t0, (unsigned long long)F[k], (unsigned long long)stats[0], (unsigned long long)stats[1]);
    }
    if (all) {
        uint8_t u[MAXN], c[MAXN];
        for (int i = 0; i < n; i++) u[i] = (uint8_t)i;
        int changed;
        printf("all values:\n");
        do {
            code_from(u, c, n, 0);
            for (int i = 0; i < n; i++) printf(i ? " %d" : "%d", u[i] + 1);
            printf("  %llu\n", (unsigned long long)T[rank_of(c, n)]);
        } while (next_perm_suffix(u, 0, n, &changed));
    }
    free_records(recs);
    if (T != T1) free(T);
    return 0;
}
