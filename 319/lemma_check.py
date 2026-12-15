#!/usr/bin/env python3
"""Lemma: N = k p^j with p prime, p > k, j >= 1, p not in E_k, and f(N-1) >= k  ==>  f(N) = f(N-1).
Lists the N in a range where the lemma applies and checks it against computed values."""
import sys, json, math
def lpf(n):
    best, d, m = 1, 2, n
    while d * d <= m:
        while m % d == 0: best, m = d, m // d
        d += 1
    return max(best, m) if m > 1 else best
def primefac(n):
    n=abs(n); out=set(); d=2
    while d*d<=n:
        while n%d==0: out.add(d); n//=d
        d+=1
    if n>1: out.add(n)
    return out
_E = {}
def E_k(k):
    if k not in _E:
        L = math.lcm(*range(1, k + 1))
        sums = {L // k}
        for m in range(1, k):
            v = L // m
            sums = sums | {s + v for s in sums} | {s - v for s in sums}
        ex = set()
        for s in sums:
            if s: ex |= {p for p in primefac(s) if p > k}
        _E[k] = (ex, 0 in sums)
    return _E[k]
def lemma_applies(N):
    if N < 2: return None
    p = lpf(N); j = 0; k = N
    while k % p == 0: k //= p; j += 1
    if k >= p: return None
    ex, zero = E_k(k)
    if p in ex: return None
    return (k, p, j, zero)
if __name__ == "__main__":
    vals = {}
    for fn in sys.argv[1:]:
        for l in open(fn):
            r = json.loads(l); vals[r["N"]] = r["f"]
    bad = 0; app = 0
    for N in sorted(vals):
        la = lemma_applies(N)
        if la and N - 1 in vals:
            app += 1
            k = la[0]
            if not (vals[N] == vals[N - 1] or (la[3] and vals[N] <= k)):
                bad += 1; print("VIOLATION", N, la, vals[N - 1], vals[N])
    print("lemma applies to", app, "N; violations:", bad)
