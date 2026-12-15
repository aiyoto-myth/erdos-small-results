#!/usr/bin/env python3
"""Run the C++ DP for an explicit list of N (independently), each with lower bound LB
(any proven lower bound for f(N), e.g. f(M) for M < N).  Verifies witnesses exactly.
Usage: run_list.py BINARY LB out.jsonl N1 N2 ..."""
import sys, json, subprocess, time, os
from fractions import Fraction
from dp319_export import export
binary, LB, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
for N in map(int, sys.argv[4:]):
    t0 = time.time()
    tmp = f"/tmp/e319_graph_{os.getpid()}_{N}.txt"
    nst = export(N, tmp)
    t1 = time.time()
    p = subprocess.run([binary, tmp, str(LB)], capture_output=True, text=True)
    os.remove(tmp)
    assert p.returncode == 0, p.stderr[-2000:]
    lines = dict(l.split(" ", 1) for l in p.stdout.strip().split("\n"))
    f = int(lines["F"])
    A = None
    if lines["A"].strip() != "none":
        A = {k: int(v) for k, v in (t.split(":") for t in lines["A"].split())}
        assert sum((Fraction(d, int(n)) for n, d in A.items()), Fraction(0)) == 0 and len(A) == f
    rec = {"N": N, "f": f, "LB_used": LB, "A": dict(sorted(A.items(), key=lambda t: int(t[0]))) if A else None,
           "graph_states": nst, "memo_calls": lines["MEMO"].strip(), "secs": round(time.time() - t0, 2),
           "export_secs": round(t1 - t0, 2), "binary": os.path.basename(binary)}
    print("RESULT", json.dumps(rec), flush=True)
    with open(out, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
