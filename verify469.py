#!/usr/bin/env python3
"""Independent verifier for the Erdős #469 census package.

Does not use census469.c.  It
  * recomputes the census from scratch to 200,000 (sigma sieve +
    Python big-int bitset subset sums) and compares with terms.txt;
  * checks terms.txt is strictly increasing, with the claimed counts,
    checkpoints, odd/even split and largest term;
  * certifies sampled terms across the full range directly from the
    definition (semiperfect by excess subset sum; primitive because
    no proper divisor is itself in the term set / semiperfect);
  * recomputes the reciprocal sum in 40-digit Decimal arithmetic;
  * checks the SHA-256 digest of the full term list (one term per
    line), so any single-term change to terms.txt is caught;
  * runs negative controls (the weird number 70 must be absent and
    must fail the semiperfect test; a tampered list -- same length,
    one term altered -- must be caught by the digest).
Prints PASS on success.
"""
import hashlib
import sys
from decimal import Decimal, getcontext

EXPECTED_COUNT = 128929
EXPECTED_LARGEST = 399995104
EXPECTED_ODD = 18183
EXPECTED_RECIP = "0.348316737148261"
# SHA-256 of terms.txt as published (one term per line, trailing
# newline): a full-list integrity check, not just length/counts.
EXPECTED_SHA256 = ("87443b224c102a4ebac6c81f362576bc69effd5da0d66f3fefe9"
                   "283dc0ec6540")
CHECKPOINTS = {1000: 19, 10000: 128, 100000: 490, 1000000: 1966,
               10000000: 11485, 100000000: 50749, 200000000: 77952,
               400000000: 128929}


def terms_digest(terms):
    return hashlib.sha256(
        ("\n".join(map(str, terms)) + "\n").encode()).hexdigest()


def divisors(n):
    ds = []
    d = 1
    while d * d <= n:
        if n % d == 0:
            ds.append(d)
            if d * d != n:
                ds.append(n // d)
        d += 1
    return sorted(ds)


def is_semiperfect(n):
    proper = divisors(n)[:-1]
    excess = sum(proper) - n
    if excess < 0:
        return False
    reach = 0
    i = 0
    while i < len(proper) and proper[i] <= reach + 1:
        reach += proper[i]
        i += 1
    if excess <= reach:
        return True
    bits = (1 << (reach + 1)) - 1
    for d in proper[i:]:
        if d <= excess:
            bits |= bits << d
            if (bits >> excess) & 1:
                return True
    return (bits >> excess) & 1 == 1


def census_bruteforce(limit):
    sigma = [0] * (limit + 1)
    for d in range(1, limit + 1):
        for m in range(d, limit + 1, d):
            sigma[m] += d
    marked = bytearray(limit + 1)
    terms = []
    for n in range(2, limit + 1):
        if marked[n] or sigma[n] < 2 * n:
            continue
        excess = sigma[n] - 2 * n
        proper = [d for d in divisors(n) if d < n]
        bits = 1
        for d in proper:
            if d <= excess:
                bits |= bits << d
        if (bits >> excess) & 1:
            terms.append(n)
            for m in range(2 * n, limit + 1, n):
                marked[m] = 1
    return terms


def main():
    terms = [int(x) for x in open("terms.txt") if x.strip()]
    assert terms_digest(terms) == EXPECTED_SHA256, \
        "terms.txt digest mismatch: list differs from the published one"
    assert terms == sorted(set(terms)), "terms not strictly increasing"
    assert terms[:6] == [6, 20, 28, 88, 104, 272], terms[:6]
    if EXPECTED_COUNT is not None:
        assert len(terms) == EXPECTED_COUNT, (len(terms), EXPECTED_COUNT)
        assert terms[-1] == EXPECTED_LARGEST, (terms[-1], EXPECTED_LARGEST)
        assert sum(t & 1 for t in terms) == EXPECTED_ODD
    for bound, count in CHECKPOINTS.items():
        got = sum(1 for t in terms if t <= bound)
        assert got == count, (bound, got, count)

    brute = census_bruteforce(200_000)
    assert brute == [t for t in terms if t <= 200_000], "brute census mismatch"
    print(f"brute-force census to 200000 agrees ({len(brute)} terms)")

    termset = set(terms)
    # sampled certification across the full range
    idx = list(range(0, len(terms), max(1, len(terms) // 60))) + [len(terms) - 1]
    for i in idx:
        n = terms[i]
        assert is_semiperfect(n), f"term {n} not semiperfect"
        # A semiperfect proper divisor would contain a primitive
        # pseudoperfect divisor, which would appear in the list.
        for d in divisors(n)[:-1]:
            assert d not in termset, f"term {n} has primitive divisor {d}"
    print(f"certified {len(idx)} sampled terms from the definition")

    getcontext().prec = 40
    recip = sum((Decimal(1) / Decimal(t) for t in terms), Decimal(0))
    print(f"reciprocal sum = {recip:.15f}")
    if EXPECTED_RECIP is not None:
        assert f"{recip:.15f}" == EXPECTED_RECIP, (f"{recip:.15f}", EXPECTED_RECIP)

    # negative controls
    assert 70 not in termset and not is_semiperfect(70), "70 is weird"
    assert not is_semiperfect(12) or 12 not in termset  # 12 = multiple of 6
    assert 12 not in termset and 36 not in termset
    # Tampered-list controls: the digest must catch both a truncated
    # list and a same-length list with a single term altered (the
    # latter passes every count/checkpoint/odd-even check above).
    assert terms_digest(terms[:-1]) != EXPECTED_SHA256
    tampered = list(terms)
    i = tampered.index(399995068)
    tampered[i] = 399995070
    assert len(tampered) == len(terms)
    assert tampered == sorted(set(tampered))
    assert terms_digest(tampered) != EXPECTED_SHA256, \
        "tampered list was not caught"
    print("negative controls ok (incl. same-length tampered list "
          "caught by SHA-256 digest)")
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
