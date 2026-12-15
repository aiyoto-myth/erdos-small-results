#!/usr/bin/env python3
"""Independent brute-force reference for Erdos #585 (shares no code with e585x.c).
Reads graph6 lines on stdin; prints '<g6> good|bad'.
Definition used directly: G is bad iff there is a vertex set S (|S|>=3) and two
cycles of G with vertex set S and no common edge. A cycle with vertex set S is a
Hamiltonian cycle of G[S]; enumerate them by permutations of S fixing min(S)."""
import sys
from itertools import combinations, permutations

def parse_g6(s):
    n = ord(s[0]) - 63
    bits = []
    for ch in s[1:]:
        x = ord(ch) - 63
        bits.extend((x >> (5 - i)) & 1 for i in range(6))
    E = set(); k = 0
    for j in range(1, n):
        for i in range(j):
            if bits[k]: E.add(frozenset((i, j)))
            k += 1
    return n, E

def bad(n, E):
    for size in range(3, n + 1):
        for S in combinations(range(n), size):
            first, rest = S[0], S[1:]
            cycles = []
            for p in permutations(rest):
                if p[0] > p[-1]:
                    continue  # each undirected cycle once
                seq = (first,) + p
                es = [frozenset((seq[i], seq[(i + 1) % size])) for i in range(size)]
                if all(e in E for e in es):
                    cycles.append(frozenset(es))
            for a, b in combinations(cycles, 2):
                if not (a & b):
                    return True
    return False

for line in sys.stdin:
    line = line.strip()
    if not line:
        continue
    n, E = parse_g6(line)
    print(line, "bad" if bad(n, E) else "good")
