#!/usr/bin/env python3
"""Exact f(N) for Erdos #319 (OEIS A402839): configuration DP + branch and bound.

Elements 1..N are processed in order of decreasing largest prime factor P(n);
values are scaled by L = lcm(1..N) (exact integers).

Plain layer graph (no minimality):  F[i] = partial sums s reachable after the
first i elements such that s is still 'viable' (L*s/L has no prime in its
denominator larger than every prime still available, and |s| <= remaining total).
G[i] subset F[i]: sums from which 0 can still be reached.  UB[i][s] = max number
of further elements on a path s -> 0 (ignoring minimality).

Search (decision version, need >= T): e = first chosen element (sign +).  State
(i, s, R): s = sum of chosen, R = sums of nonempty subsets of (chosen - e) that
lie in G[i] (only those can still be cancelled by a future subset; a subset sum
of the prefix that is cancelled later must be viable and is automatically in
F[i]).  A is a minimal zero-sum set  iff  s(A)=0 and no nonempty subset of
A-{e} sums to 0 (complement argument)  iff  we never create 0 in R.
Failures are memoised as fail[(i,s,R)] = smallest 'need' shown impossible.
Usage: dp319v2.py N0 N1 out.jsonl [LB_of_N0-1]
"""
import sys, math, json, time
from fractions import Fraction

sys.setrecursionlimit(1000000)


def lpf(n):
    best, d, m = 1, 2, n
    while d * d <= m:
        while m % d == 0:
            best, m = d, m // d
        d += 1
    return max(best, m) if m > 1 else best


def setup(N):
    L = 1
    for k in range(1, N + 1):
        L = L * k // math.gcd(L, k)
    def vq(n, q):
        v = 0
        while n % q == 0:
            n //= q
            v += 1
        return v
    # order: decreasing largest prime factor, then decreasing valuation at that prime
    elems = sorted(range(1, N + 1), key=lambda n: (-lpf(n), -vq(n, lpf(n)) if n > 1 else 0, n))
    E = len(elems)
    vals = [L // n for n in elems]
    rem = [0] * (E + 1)
    for i in range(E - 1, -1, -1):
        rem[i] = rem[i + 1] + vals[i]
    primes = [q for q in range(2, N + 1) if lpf(q) == q]
    # M[i]: viable scaled values x (after elems[:i]) satisfy v_q(x) >= a_q - r_q(i),
    # r_q(i) = max v_q over the remaining elements elems[i:]  (exact necessary condition)
    M = [1] * (E + 1)
    rq = {q: 0 for q in primes}
    for i in range(E, -1, -1):
        if i < E:
            n = elems[i]
            for q in primes:
                if n % q == 0:
                    rq[q] = max(rq[q], vq(n, q))
        m = 1
        for q in primes:
            a = vq(L, q)
            m *= q ** (a - rq[q])
        M[i] = m
    F = [set() for _ in range(E + 1)]
    F[0] = {0}
    for i in range(E):
        v, mod, r = vals[i], M[i + 1], rem[i + 1]
        nf = F[i + 1]
        for s in F[i]:
            for t in (s, s + v, s - v):
                if t % mod == 0 and abs(t) <= r:
                    nf.add(t)
    UB = [dict() for _ in range(E + 1)]
    if 0 in F[E]:
        UB[E][0] = 0
    for i in range(E - 1, -1, -1):
        v = vals[i]
        nxt = UB[i + 1]
        cur = UB[i]
        for s in F[i]:
            b = -1
            if s in nxt:
                b = nxt[s]
            if s + v in nxt:
                b = max(b, nxt[s + v] + 1)
            if s - v in nxt:
                b = max(b, nxt[s - v] + 1)
            if b >= 0:
                cur[s] = b
    return L, elems, vals, UB


def solve(N, LB=0, verbose=False):
    L, elems, vals, UB = setup(N)
    E = len(elems)
    fail = {}
    stats = {"calls": 0}

    def feas(i, s, R, need):
        """Return list of (index, sign) for a valid completion with >= need
        further elements, or None."""
        stats["calls"] += 1
        ub = UB[i].get(s, -1)
        if ub < need:
            return None
        if i == E:
            return []  # s == 0 guaranteed by UB
        key = (i, s, R)
        f = fail.get(key)
        if f is not None and need >= f:
            return None
        v = vals[i]
        G1 = UB[i + 1]
        # try taking first (larger sets), then skipping
        for d in (v, -v):
            t = s + d
            if t not in G1 or -d in R:
                continue
            nR = {x for x in R if x in G1}
            ok = True
            for x in R:
                y = x + d
                if y in G1:
                    nR.add(y)
            if d in G1:
                nR.add(d)
            if 0 in nR:
                continue
            res = feas(i + 1, t, frozenset(nR), need - 1)
            if res is not None:
                return [(i, 1 if d > 0 else -1)] + res
        if s in G1:
            res = feas(i + 1, s, frozenset(x for x in R if x in G1), need)
            if res is not None:
                return res
        if f is None or need < f:
            fail[key] = need
        return None

    best, bestA = LB, None
    T = LB + 1
    while True:
        found = None
        for j in range(E):
            v = vals[j]
            if v not in UB[j + 1]:
                continue
            res = feas(j + 1, v, frozenset(), T - 1)
            if res is not None:
                found = [(j, 1)] + res
                break
        if found is None:
            break
        A = {elems[k]: sg for k, sg in found}
        best, bestA = len(A), A
        if verbose:
            print(f"  N={N} found size {len(A)}", flush=True)
        T = len(A) + 1
    return best, bestA, len(fail), stats["calls"]


if __name__ == "__main__":
    N0, N1 = int(sys.argv[1]), int(sys.argv[2])
    out = sys.argv[3]
    LB = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    prevA = None
    for N in range(N0, N1 + 1):
        t0 = time.time()
        f, A, nfail, calls = solve(N, LB, verbose=True)
        if A is None:
            # nothing larger than LB; witness from previous N (f is monotone)
            A = prevA
        if A is not None:
            assert sum((Fraction(d, n) for n, d in A.items()), Fraction(0)) == 0
            assert len(A) == f
        rec = {"N": N, "f": f, "A": {str(k): v for k, v in sorted(A.items())} if A else {},
               "memo": nfail, "calls": calls, "secs": round(time.time() - t0, 2)}
        print("RESULT", json.dumps(rec), flush=True)
        with open(out, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        LB, prevA = f, A
