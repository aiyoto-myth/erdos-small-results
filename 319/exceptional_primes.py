#!/usr/bin/env python3
"""E_k: primes p > k dividing some nonzero  sum_{m in M} eps_m * lcm(1..k)/m  with k in M subset [1..k].
Lemma: for prime p > k, j >= 1, N = k p^j, p not in E_k  ==>  f(N) <= max(f(N-1), Z_k),
where Z_k = 0 if no exact zero-sum {+-1/m : m in M, k in M} exists, else <= k."""
import math, itertools, sys
from fractions import Fraction
def primefac(n):
    n=abs(n); out=set(); d=2
    while d*d<=n:
        while n%d==0: out.add(d); n//=d
        d+=1
    if n>1: out.add(n)
    return out
K=int(sys.argv[1]) if len(sys.argv)>1 else 12
for k in range(1,K+1):
    L=math.lcm(*range(1,k+1))
    vals=[L//m for m in range(1,k)]
    sums={L//k}  # sums including the k-term with sign +, over subsets of others with signs
    for v in vals:
        sums = sums | {s+v for s in sums} | {s-v for s in sums}
    zero = 0 in sums
    ex=set()
    for s in sums:
        if s: ex |= {p for p in primefac(s) if p>k}
    print(k, "exact-zero-possible" if zero else "no-exact-zero", "E_k =", sorted(ex) if len(ex)<40 else f"{len(ex)} primes, max {max(ex)}")
