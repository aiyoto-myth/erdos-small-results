#!/usr/bin/env python3
"""Print edge-count distribution of graph6 lines on stdin."""
import sys, collections
c = collections.Counter()
for line in sys.stdin:
    s = line.strip()
    if not s: continue
    c[sum(bin(ord(ch) - 63).count('1') for ch in s[1:])] += 1
print(' '.join(f'{k}:{c[k]}' for k in sorted(c)))
