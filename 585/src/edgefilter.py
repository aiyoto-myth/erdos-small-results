#!/usr/bin/env python3
"""Keep graph6 lines (stdin) whose edge count equals argv[1] (or lies in argv[1]..argv[2])."""
import sys
lo = int(sys.argv[1]); hi = int(sys.argv[2]) if len(sys.argv) > 2 else lo
for line in sys.stdin:
    s = line.strip()
    if s and lo <= sum(bin(ord(c) - 63).count('1') for c in s[1:]) <= hi:
        print(s)
