#!/usr/bin/env python3
"""Export the layer graph of dp319v2.setup(N) as a compact text file for dp319.cpp.
Format:
  N E
  elems (E numbers, processing order)
  for i in 0..E:  n_i idx0_i   then n_i lines: UB [t0 t1 t2]   (t* only for i<E)
t0 = index in layer i+1 of s (skip), t1 = of s+v_i, t2 = of s-v_i, -1 if absent.
"""
import sys
from dp319v3 import setup


def export(N, path):
    L, elems, vals, UB = setup(N)
    E = len(elems)
    keys = [sorted(UB[i]) for i in range(E + 1)]
    idx = [{s: k for k, s in enumerate(keys[i])} for i in range(E + 1)]
    with open(path, "w") as fh:
        fh.write(f"{N} {E}\n")
        fh.write(" ".join(map(str, elems)) + "\n")
        for i in range(E + 1):
            fh.write(f"{len(keys[i])} {idx[i].get(0, -1)}\n")
            for s in keys[i]:
                if i < E:
                    v = vals[i]
                    nx = idx[i + 1]
                    fh.write(f"{UB[i][s]} {nx.get(s, -1)} {nx.get(s + v, -1)} {nx.get(s - v, -1)}\n")
                else:
                    fh.write(f"{UB[i][s]}\n")
    return sum(len(k) for k in keys)


if __name__ == "__main__":
    print(export(int(sys.argv[1]), sys.argv[2]))
