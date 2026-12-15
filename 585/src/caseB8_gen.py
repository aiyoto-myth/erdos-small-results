#!/usr/bin/env python3
"""Case B with |I| = 8: I = {0..7} independent, degree 6, J = {8..14};
each I-vertex is adjacent to all of J but one vertex. Output the bipartite graphs."""
from itertools import combinations_with_replacement
def g6(n, adj):
    bits = [1 if j in adj[i] else 0 for j in range(1, n) for i in range(j)]
    while len(bits) % 6: bits.append(0)
    return chr(63 + n) + ''.join(chr(63 + int(''.join(map(str, bits[k:k+6])), 2)) for k in range(0, len(bits), 6))
J = list(range(8, 15))
for ms in combinations_with_replacement(J, 8):
    adj = [set() for _ in range(15)]
    for i, m in enumerate(ms):
        for j in J:
            if j != m: adj[i].add(j); adj[j].add(i)
    print(g6(15, adj))
