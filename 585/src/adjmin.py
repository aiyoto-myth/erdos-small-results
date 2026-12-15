#!/usr/bin/env python3
"""Print graph6 lines (stdin) that have two adjacent vertices both of minimum degree;
argv[1] (optional) = required minimum degree."""
import sys
want = int(sys.argv[1]) if len(sys.argv) > 1 else None
for line in sys.stdin:
    s = line.strip()
    if not s: continue
    n = ord(s[0]) - 63; bits = []
    for ch in s[1:]:
        x = ord(ch) - 63; bits += [(x >> (5 - i)) & 1 for i in range(6)]
    E = []; k = 0
    for j in range(1, n):
        for i in range(j):
            if bits[k]: E.append((i, j))
            k += 1
    deg = [0] * n
    for a, b in E: deg[a] += 1; deg[b] += 1
    d = min(deg)
    if want is not None and d != want: continue
    if any(deg[a] == d and deg[b] == d for a, b in E): print(s)
