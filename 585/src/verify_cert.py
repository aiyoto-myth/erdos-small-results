#!/usr/bin/env python3
"""Independent certificate verifier (shares no code with e585x.c).
Each line: '<g6> C1 C2' with C1, C2 vertex sequences joined by '-'.
Checks: C1 and C2 are cycles of the graph (distinct vertices, length>=3, all
consecutive pairs incl. closing pair are edges), same vertex set, no common edge.
Optional argument: a file of graph6 lines that must all be certified."""
import sys

def parse_g6(s):
    n = ord(s[0]) - 63
    bits = []
    for ch in s[1:]:
        x = ord(ch) - 63
        bits.extend((x >> (5 - i)) & 1 for i in range(6))
    E = set(); k = 0
    for j in range(1, n):
        for i in range(j):
            if bits[k]: E.add((i, j))
            k += 1
    return n, E

def cyc_edges(seq, n, E):
    if len(seq) < 3 or len(set(seq)) != len(seq) or any(not 0 <= v < n for v in seq):
        return None
    es = set()
    for i in range(len(seq)):
        a, b = seq[i], seq[(i + 1) % len(seq)]
        e = (min(a, b), max(a, b))
        if e not in E:
            return None
        es.add(e)
    return es

ok = bad = 0
need_seen = len(sys.argv) > 1   # only keep graph names when a must-cover list is given
seen = set()
for line in sys.stdin:
    parts = line.split()
    if not parts:
        continue
    try:
        g, c1, c2 = parts
        n, E = parse_g6(g)
        s1 = [int(x) for x in c1.split('-')]; s2 = [int(x) for x in c2.split('-')]
        e1 = cyc_edges(s1, n, E); e2 = cyc_edges(s2, n, E)
        if e1 is None or e2 is None or set(s1) != set(s2) or (e1 & e2):
            raise ValueError
        ok += 1
        if need_seen: seen.add(g)
    except Exception:
        bad += 1
        print("INVALID:", line.strip())
missing = 0
if len(sys.argv) > 1:
    for line in open(sys.argv[1]):
        g = line.split()[0] if line.split() else None
        if g and g not in seen:
            missing += 1
print(f"valid {ok} invalid {bad} missing {missing}")
