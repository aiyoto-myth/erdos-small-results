#!/usr/bin/env python3
"""Case B of the a(15) <= 48 argument.
I = {0..6} (degree-6 vertices, independent), J = {7..14} (degree-7 vertices).
Each I-vertex is adjacent to all of J except a 'missing pair'. Output (graph6) the
bipartite graph I-J for every multiset of 7 missing pairs (vertex i misses pairs[i];
since I-vertices are interchangeable we take the pairs in nondecreasing order)."""
import sys
from itertools import combinations, combinations_with_replacement

def g6(n, adj):
    bits = []
    for j in range(1, n):
        for i in range(j):
            bits.append(1 if j in adj[i] else 0)
    while len(bits) % 6: bits.append(0)
    s = chr(63 + n)
    for k in range(0, len(bits), 6):
        x = 0
        for b in bits[k:k + 6]: x = 2 * x + b
        s += chr(63 + x)
    return s

J = list(range(7, 15))
pairs = list(combinations(J, 2))
out = sys.stdout
cnt = 0
for ms in combinations_with_replacement(range(len(pairs)), 7):
    miss = [0] * 15
    for p in ms:
        a, b = pairs[p]; miss[a] += 1; miss[b] += 1
    # J-internal graph must be simple with degree miss[j] <= 7 (8 J-vertices: max 7)
    if max(miss) > 7: continue
    adj = [set() for _ in range(15)]
    for i, p in enumerate(ms):
        for j in J:
            if j not in pairs[p]:
                adj[i].add(j); adj[j].add(i)
    out.write(g6(15, adj) + "\n"); cnt += 1
sys.stderr.write(f"generated {cnt}\n")
