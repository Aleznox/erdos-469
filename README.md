# Erdős Problem #469: primitive pseudoperfect census to 4·10^8

## Claim (finite partial advance; not a solution of #469)

A positive integer `n` is pseudoperfect (semiperfect) if it is a sum of
distinct proper divisors of itself, and primitive pseudoperfect if no
proper divisor of `n` is pseudoperfect. Let `A` be the set of primitive
pseudoperfect numbers (OEIS A006036). Then:

- `|{n in A : n <= 4·10^8}| = 128929` (full list in `terms.txt`);
- the largest term `<= 4·10^8` is `399995104`;
- `18183` terms are odd and `110746` are even;
- the reciprocal partial sum is
  `sum_{n in A, n <= 4·10^8} 1/n = 0.348316737148261`
  (15 decimal places, recomputed in 40-digit Decimal arithmetic);
- checkpoint counts: 19 (10^3), 128 (10^4), 490 (10^5), 1966 (10^6),
  11485 (10^7), 50749 (10^8), 77952 (2·10^8), 128929 (4·10^8).

This extends the verified census to 10^8 of David Balsa (see Prior
work) by a factor of 4; the new content is the 78180 terms in
`(10^8, 4·10^8]` and the extended reciprocal partial sum.

## Prior work and credit

- #469 (Benkoski–Erdős, 1974) asks whether `sum_{n in A} 1/n`
  converges. Convergence was proved by Zachary J. Lewis (2026), with a
  kernel-checked Lean formalisation (independent human review reported
  pending as of September 2026). This package is only an exact finite
  census; it gives no tail bound and no new proof of convergence.
- OEIS A006036 lists the first 69 terms and a b-file with 10000 terms.
- **David Balsa** (`davidbp87-droid/erdos-469-primitive-pseudoperfect-census`,
  commit 38129a8; Erdős Problem a Day submission `492ezo`, VERIFIED
  2026-12-27) computed the exact census to 10^8: 50749 terms, largest
  99990784, 7565 odd / 43184 even, reciprocal sum 0.347948481338446.
  Our program reproduces every one of those figures exactly at 10^8
  (including his candidate statistics: 224458 unmarked abundant
  candidates, 173709 weird, largest excess 7115980) as a positive
  control; the method below follows the same mathematical outline he
  used, with our own implementation.

## Novelty check (2026-12-29)

Checked before computing: Erdős Problem a Day submission `492ezo`;
web and GitHub search for an Erdős #469 primitive pseudoperfect census
beyond 10^8 (only Balsa's repository located). Absence of a located
source is not proof none exists; no priority claim is made.
Re-checked before submission.

## Method and exactness

Every multiple of a pseudoperfect number is pseudoperfect (scale the
divisor sum), so scanning `n` in increasing order and marking proper
multiples of each primitive found classifies everything: an unmarked
`n` with `sigma(n) >= 2n` is primitive pseudoperfect iff the excess
`E = sigma(n) - 2n` is a subset sum of its proper divisors
(complement-subset equivalence); otherwise it is weird and marks
nothing. Perfect numbers are primitive pseudoperfect.

`census469.c` (own implementation) computes `sigma(n)` block by block
by segmented factorisation with primes `<= sqrt(N)`, tests each
block's unmarked abundant candidates in parallel (marking by in-block
primitives is then applied in increasing order, so classification is
exactly the sequential one), and decides the excess subset sum by the
covering observation (sorted proper divisors
`d_i <= 1 + d_1 + ... + d_{i-1}` realise every sum up to their total)
followed by a bitset shift-or over the remaining proper divisors
`<= E`, capped at `E`. Final run statistics: 834707 candidates
tested, 705778 weird, 128929 primitive, largest excess
`E = 28388020`.

`verify469.py` is independent of the census code: it recomputes the
census from scratch to 200,000 (sigma sieve + big-int bitset subset
sums; 667 terms, matching), checks the SHA-256 digest of the full
`terms.txt` list (so any single-term change is caught), the claimed
counts, checkpoints and odd/even split, certifies 62 sampled terms
across the full range directly from the definition, recomputes the
reciprocal sum in 40-digit Decimal arithmetic, and runs negative
controls (the weird number 70 and multiples of 6 must be absent; a
same-length tampered list, 399995068 changed to 399995070, must be
caught by the digest). It prints `PASS`.

## Reproduce

    gcc -O3 -march=native -fopenmp -o census469 census469.c
    OMP_NUM_THREADS=4 ./census469 400000000 > terms.txt
    python3 verify469.py

Timings (4 threads): control run to 10^8 in 14.6 s; main run to
4·10^8 in 145 s wall. Memory is dominated by the marking array
(1 byte per integer up to `N`). Without OpenMP it also builds and
runs, slower. Not peer reviewed. MIT licence.

## AI assistance

The search, computation and code were produced with AI assistance
(Muse, Meta), declared here and in the submission.
