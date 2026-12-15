#!/usr/bin/env python3
"""g(N) = max size of a signed zero-sum subset of [1..N] WITHOUT minimality = OEIS A386820.
Exact layer DP (dp319v3.setup); reconstructs a witness and checks it with fractions.
Usage: relax_ub.py N0 N1 out.jsonl"""
import sys, json, time
from fractions import Fraction
from dp319v3 import setup
out = sys.argv[3]
for N in range(int(sys.argv[1]), int(sys.argv[2]) + 1):
    t0 = time.time()
    L, elems, vals, UB = setup(N)
    g = UB[0].get(0, 0)
    A, s = {}, 0
    for i in range(len(elems)):
        v = vals[i]
        need = UB[i][s]
        for d in (0, v, -v):
            if UB[i + 1].get(s + d, -1) + (d != 0) == need:
                if d:
                    A[elems[i]] = 1 if d > 0 else -1
                s += d
                break
    assert s == 0 and len(A) == g
    assert sum((Fraction(d, n) for n, d in A.items()), Fraction(0)) == 0
    rec = {"N": N, "g": g, "A": {str(k): A[k] for k in sorted(A)}, "secs": round(time.time() - t0, 2)}
    print(N, g, rec["secs"], flush=True)
    with open(out, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
