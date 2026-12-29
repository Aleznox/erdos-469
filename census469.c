/* Erdős #469: exact census of primitive pseudoperfect (semiperfect)
 * numbers n <= N.  Own implementation.
 *
 * n is pseudoperfect if n is a sum of distinct proper divisors of n;
 * primitive if no proper divisor of n is pseudoperfect.
 *
 * Method: every multiple of a pseudoperfect number is pseudoperfect
 * (scale the divisor sum).  Scan n increasing, marking proper
 * multiples of each primitive found.  An unmarked n with sigma(n) >= 2n
 * is primitive pseudoperfect iff the excess E = sigma(n) - 2n is a
 * subset sum of its proper divisors (complement-subset equivalence:
 * proper divisors sum to sigma(n)-n, so a subset summing to n exists
 * iff the complementary subset sums to E).  Unmarked abundant n failing
 * the test are weird and mark nothing.
 *
 * sigma(n) is computed block by block by segmented factorisation with
 * primes <= sqrt(N) (OpenMP over sub-blocks; the scan itself is
 * sequential because marking depends on earlier primitives).
 * The subset-sum test uses the covering observation (sorted proper
 * divisors d_i <= 1 + d_1 + ... + d_{i-1} realise every sum up to
 * their total) followed by a bitset shift-or over the remaining
 * proper divisors <= E, capped at E.
 *
 * Usage: ./census469 N > terms.txt   (statistics on stderr)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static uint32_t *primes;
static int nprimes;

static void sieve_primes(uint32_t lim) {
    uint8_t *comp = calloc(lim + 1, 1);
    primes = malloc((lim + 1) * sizeof(uint32_t));
    nprimes = 0;
    for (uint32_t i = 2; i <= lim; i++) {
        if (!comp[i]) {
            primes[nprimes++] = i;
            if ((uint64_t)i * i <= lim)
                for (uint64_t j = (uint64_t)i * i; j <= lim; j += i) comp[j] = 1;
        }
    }
    free(comp);
}

static int cmp_u32(const void *a, const void *b) {
    uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b;
    return (x > y) - (x < y);
}

/* Is E a subset sum of the proper divisors of n?  (E = sigma(n)-2n >= 0) */
static int excess_representable(uint32_t n, uint64_t E) {
    if (E == 0) return 1; /* perfect */
    /* factor n by trial division */
    uint32_t rem = n;
    uint32_t fp[16]; int fe[16]; int nf = 0;
    for (int i = 0; i < nprimes && (uint64_t)primes[i] * primes[i] <= rem; i++) {
        uint32_t p = primes[i];
        if (rem % p == 0) {
            int e = 0;
            while (rem % p == 0) { rem /= p; e++; }
            fp[nf] = p; fe[nf] = e; nf++;
        }
    }
    if (rem > 1) { fp[nf] = rem; fe[nf] = 1; nf++; }
    /* all divisors */
    uint32_t divs[8192];
    int nd = 1; divs[0] = 1;
    for (int i = 0; i < nf; i++) {
        int cur = nd; uint64_t mul = 1;
        for (int e = 1; e <= fe[i]; e++) {
            mul *= fp[i];
            for (int j = 0; j < cur; j++) divs[nd++] = (uint32_t)(divs[j] * mul);
        }
    }
    qsort(divs, nd, sizeof(uint32_t), cmp_u32);
    /* proper divisors are divs[0..nd-2] (divs[nd-1] = n) */
    uint64_t reach = 0;
    int idx = 0;
    while (idx < nd - 1 && (uint64_t)divs[idx] <= reach + 1) {
        reach += divs[idx];
        idx++;
    }
    if (E <= reach) return 1;
    size_t words = (size_t)((E + 64) / 64);
    uint64_t *bits = calloc(words, sizeof(uint64_t));
    if (!bits) { fprintf(stderr, "oom bitset\n"); exit(1); }
    /* set bits 0..reach */
    size_t full = (size_t)((reach + 1) / 64);
    for (size_t i = 0; i < full && i < words; i++) bits[i] = ~0ULL;
    if (full < words && (reach + 1) % 64 != 0)
        bits[full] = (1ULL << ((reach + 1) % 64)) - 1;
    int found = 0;
    uint64_t maxsum = reach;
    for (int i = idx; i < nd - 1 && !found; i++) {
        uint64_t d = divs[i];
        if (d > E) break; /* sorted */
        maxsum += d; if (maxsum > E) maxsum = E;
        size_t wlim = (size_t)(maxsum / 64) + 1;
        if (wlim > words) wlim = words;
        size_t ws = (size_t)(d / 64);
        int bs = (int)(d % 64);
        for (size_t w = wlim; w-- > 0; ) {
            uint64_t v = 0;
            if (w >= ws) v |= bits[w - ws] << bs;
            if (bs && w >= ws + 1) v |= bits[w - ws - 1] >> (64 - bs);
            bits[w] |= v;
        }
        if (bits[E / 64] & (1ULL << (E % 64))) found = 1;
    }
    free(bits);
    return found;
}

int main(int argc, char **argv) {
    if (argc != 2) { fprintf(stderr, "usage: census469 N\n"); return 1; }
    uint32_t N = (uint32_t)strtoul(argv[1], NULL, 10);
    uint32_t sq = 1;
    while ((uint64_t)(sq + 1) * (sq + 1) <= N) sq++;
    sieve_primes(sq + 1);

    uint8_t *marked = calloc((size_t)N + 1, 1);
    if (!marked) { fprintf(stderr, "oom marked\n"); return 1; }

    const uint32_t B = 1u << 20;
    uint32_t *rem = malloc(B * sizeof(uint32_t));
    uint64_t *sig = malloc(B * sizeof(uint64_t));

    uint64_t candidates = 0, weird = 0, primitive = 0, odd = 0;
    uint64_t maxE = 0; uint32_t largest = 0;
    long double recip = 0;
    uint32_t checkpoints[] = {1000, 10000, 100000, 1000000, 10000000,
                              100000000, 200000000, 400000000};
    int ncp = sizeof(checkpoints) / sizeof(checkpoints[0]);
    int cp = 0;

    for (uint32_t L = 1; L <= N; ) {
        uint32_t R = L + B - 1;
        if (R > N || R < L) R = N;
        uint32_t len = R - L + 1;
        /* segmented sigma, parallel over sub-blocks */
#ifdef _OPENMP
#pragma omp parallel
        {
            int tid = omp_get_thread_num(), nt = omp_get_num_threads();
            uint32_t lo = L + (uint32_t)((uint64_t)len * tid / nt);
            uint32_t hi = L + (uint32_t)((uint64_t)len * (tid + 1) / nt) - 1;
            if (lo <= hi) {
#else
            uint32_t lo = L, hi = R;
            {
#endif
                for (uint32_t n = lo; n <= hi; n++) {
                    rem[n - L] = n; sig[n - L] = 1;
                }
                for (int i = 0; i < nprimes; i++) {
                    uint32_t p = primes[i];
                    if ((uint64_t)p * p > R) break;
                    uint32_t start = (lo + p - 1) / p * p;
                    for (uint32_t m = start; m <= hi; m += p) {
                        uint32_t x = rem[m - L];
                        if (x % p == 0) {
                            uint64_t term = 1, pw = 1;
                            while (x % p == 0) { x /= p; pw *= p; term += pw; }
                            rem[m - L] = x;
                            sig[m - L] *= term;
                        }
                        if (m > hi - p) break;
                    }
                }
                for (uint32_t n = lo; n <= hi; n++) {
                    uint32_t x = rem[n - L];
                    if (x > 1) sig[n - L] *= (uint64_t)x + 1;
                }
            }
#ifdef _OPENMP
        }
#endif
        /* Collect this block's unmarked abundant candidates and test
         * them in parallel.  Marking by primitives inside the block is
         * applied afterwards in increasing order, so a candidate that
         * is a proper multiple of an in-block primitive is skipped at
         * resolution time even though it was pre-tested; this does not
         * affect the classification. */
        static uint32_t *cand_n = NULL;
        static uint64_t *cand_E = NULL;
        static uint8_t *cand_res = NULL;
        static size_t cand_cap = 0;
        size_t ncand = 0;
        for (uint32_t n = L; n <= R; n++) {
            if (n >= 2 && !marked[n] && sig[n - L] >= 2ULL * n) {
                if (ncand == cand_cap) {
                    cand_cap = cand_cap ? cand_cap * 2 : 8192;
                    cand_n = realloc(cand_n, cand_cap * sizeof(uint32_t));
                    cand_E = realloc(cand_E, cand_cap * sizeof(uint64_t));
                    cand_res = realloc(cand_res, cand_cap);
                }
                cand_n[ncand] = n;
                cand_E[ncand] = sig[n - L] - 2ULL * n;
                ncand++;
            }
            if (n == R) break;
        }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
        for (size_t i = 0; i < ncand; i++)
            cand_res[i] = excess_representable(cand_n[i], cand_E[i]);
        /* sequential resolution in increasing order */
        for (size_t i = 0; i < ncand; i++) {
            uint32_t n = cand_n[i];
            while (cp < ncp && checkpoints[cp] < n) {
                fprintf(stderr, "checkpoint %u count %llu\n",
                        checkpoints[cp], (unsigned long long)primitive);
                cp++;
            }
            if (marked[n]) continue;
            candidates++;
            if (cand_E[i] > maxE) maxE = cand_E[i];
            if (cand_res[i]) {
                primitive++;
                if (n & 1) odd++;
                largest = n;
                recip += 1.0L / n;
                printf("%u\n", n);
                for (uint64_t m = 2ULL * n; m <= N; m += n)
                    marked[m] = 1;
            } else {
                weird++;
            }
        }
        while (cp < ncp && checkpoints[cp] <= R) {
            fprintf(stderr, "checkpoint %u count %llu\n",
                    checkpoints[cp], (unsigned long long)primitive);
            cp++;
        }
        if (R == N) break;
        L = R + 1;
    }
    fprintf(stderr,
        "N=%u primitive=%llu odd=%llu even=%llu largest=%u "
        "candidates=%llu weird=%llu maxE=%llu recip=%.15Lf\n",
        N, (unsigned long long)primitive, (unsigned long long)odd,
        (unsigned long long)(primitive - odd), largest,
        (unsigned long long)candidates, (unsigned long long)weird,
        (unsigned long long)maxE, recip);
    return 0;
}
