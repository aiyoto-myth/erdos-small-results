#!/usr/bin/env python3
"""Independent verifier (no CP-SAT, no shared code with solve319.py).

For a signed set A (dict n -> +-1) checks:
  1. elements distinct, in [1, N];
  2. sum d(n)/n == 0 exactly (fractions.Fraction);
  3. minimality: fix e = max(A); no nonempty subset of A - {e} has signed sum 0.
     (If a nonempty proper subset A' had sum 0, then so would A - A'; one of the
     two avoids e.)  Exhaustive search over subsets, organised as a set-of-sums
     dynamic programme processing elements by decreasing largest prime factor P(n);
     after all elements with P(n) >= p have been processed, a partial sum whose
     denominator is divisible by some prime >= p can never return to 0 (the
     remaining elements only have smaller primes), so such states are dropped.
     This pruning is exact, so the check is a complete enumeration.
Usage: verify319.py results.jsonl   (lines with keys N, f, A)
"""
import sys, json
from fractions import Fraction


def lpf(n):
    best, d, m = 1, 2, n
    while d * d <= m:
        while m % d == 0:
            best, m = d, m // d
        d += 1
    return max(best, m) if m > 1 else best


def largest_prime_of(q):
    return lpf(q) if q > 1 else 1


def has_zero_subset(items):
    """items: list of (n, sign). True iff some nonempty subset has sum 0."""
    items = sorted(items, key=lambda t: (-lpf(t[0]), t[0]))
    states = {}  # Fraction -> True  (sums of nonempty subsets, kept if still viable)
    for i, (n, d) in enumerate(items):
        v = Fraction(d, n)
        new = dict(states)
        new[v] = True
        for s in states:
            new[s + v] = True
        if Fraction(0) in new:
            return True
        # primes still available among remaining items
        nxt = lpf(items[i + 1][0]) if i + 1 < len(items) else 1
        # drop states whose denominator has a prime factor > nxt
        states = {s: True for s in new if largest_prime_of(s.denominator) <= nxt}
    return False


def check(N, A):
    ns = sorted(A)
    assert len(set(ns)) == len(ns) and all(1 <= n <= N for n in ns)
    assert all(A[n] in (1, -1) for n in ns)
    if not ns:
        return True, 0
    tot = sum((Fraction(A[n], n) for n in ns), Fraction(0))
    assert tot == 0, f"sum {tot}"
    e = max(ns)
    rest = [(n, A[n]) for n in ns if n != e]
    assert not has_zero_subset(rest), "not minimal"
    return True, len(ns)


if __name__ == "__main__":
    for line in open(sys.argv[1]):
        r = json.loads(line)
        A = {int(k): v for k, v in r["A"].items()}
        ok, sz = check(r["N"], A)
        assert sz == r["f"]
        print(f"N={r['N']} |A|={sz} OK")
