#!/usr/bin/env python3
"""Exact computation of f(N) for Erdos problem #319 (OEIS A402839).

f(N) = max |A|, A subset of [1..N], with signs d(n) in {+1,-1} such that
sum_{n in A} d(n)/n = 0 and no nonempty proper subset has signed sum 0.

Method: CEGAR with CP-SAT (exact integer arithmetic).
 * Exact linear encoding of  sum x_n / n = 0  (x_n in {-1,0,1}):
   Let Ls = prod_{q<=sqrt N} q^{floor(log_q N)}.  Every n<=N is either
   sqrt(N)-smooth (then Ls/n is an integer) or n = p*m with a unique prime
   p > sqrt(N) and m <= N/p < sqrt(N).  For each such p introduce integer t_p
   with p*t_p = sum_m x_{pm} * (Ls/m).  Then
       Ls * sum x_n/n = sum_{smooth} x_n Ls/n + sum_p t_p,
   and the original equation holds iff this is 0 and every t_p is an integer
   (p-adic valuation argument: the p-part (1/p) sum x_{pm}/m must be p-integral).
 * Master problem: maximise |A| subject to the encoding, |A| >= best+1,
   symmetry breaking (smallest element of A has sign +), and "no-good" cuts:
   for every signed zero-sum set Z found so far, A (with signs) may not contain Z
   (nor -Z).  This is valid: a minimal zero-sum set W containing Z must equal Z,
   and every Z we cut is recorded as a candidate (if minimal) or decomposed.
 * Each master solution is decomposed into minimal zero-sum blocks (repeatedly
   take a minimum-cardinality nonempty zero-sum subset), every block is recorded
   and cut.  When the master is infeasible, the best recorded block is optimal.
"""
import sys, time, math, json
from fractions import Fraction
from ortools.sat.python import cp_model


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"[: min(2, n + 1)]
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(n + 1) if s[i]]


def structure(N):
    r = math.isqrt(N)
    ps = primes_upto(N)
    small = [q for q in ps if q <= r]
    big = [p for p in ps if p > r]
    Ls = 1
    for q in small:
        e = 1
        while q ** (e + 1) <= N:
            e += 1
        Ls *= q ** e
    big_of = {}
    for p in big:
        for m in range(1, N // p + 1):
            big_of[p * m] = (p, m)
    smooth = [n for n in range(1, N + 1) if n not in big_of]
    for n in smooth:
        assert Ls % n == 0
    return Ls, smooth, big, big_of


def add_zero_sum(model, N, xs, Ls, smooth, big, big_of, allowed=None):
    """xs: dict n -> IntVar in [-1,1] (or affine expr).  Adds sum xs[n]/n == 0."""
    terms = []
    for n in smooth:
        if n in xs:
            terms.append((Ls // n) * xs[n])
    for p in big:
        ms = [m for m in range(1, N // p + 1) if p * m in xs]
        if not ms:
            continue
        ub = sum(Ls // m for m in ms)
        t = model.NewIntVar(-(ub // p), ub // p, f"t{p}")
        model.Add(p * t == sum((Ls // m) * xs[p * m] for m in ms))
        terms.append(t)
    model.Add(sum(terms) == 0)


def min_zero_subset(N, items, struct, workers=4, tlimit=None):
    """items: dict n->sign.  Return a minimum-cardinality nonempty subset Z
    (dict) with sum sign/n == 0, or None."""
    Ls, smooth, big, big_of = struct
    m = cp_model.CpModel()
    sel = {n: m.NewBoolVar(f"s{n}") for n in items}
    xs = {n: items[n] * sel[n] for n in items}
    add_zero_sum(m, N, xs, Ls, smooth, big, big_of)
    m.Add(sum(sel.values()) >= 1)
    m.Minimize(sum(sel.values()))
    s = cp_model.CpSolver()
    s.parameters.num_workers = workers
    if tlimit:
        s.parameters.max_time_in_seconds = tlimit
    st = s.Solve(m)
    if st == cp_model.INFEASIBLE:
        return None
    assert st == cp_model.OPTIMAL, s.StatusName(st)
    return {n: items[n] for n in items if s.Value(sel[n])}


def frac_sum(items):
    return sum((Fraction(d, n) for n, d in items.items()), Fraction(0))


def decompose(N, items, struct, workers):
    """Split a signed zero-sum set into minimal zero-sum blocks."""
    assert frac_sum(items) == 0
    blocks = []
    rest = dict(items)
    while rest:
        # rest is zero-sum; is it minimal?  drop one element e and look for a
        # nonempty zero-sum subset of rest - {e}; if none, rest is minimal.
        e = max(rest)
        sub = {n: d for n, d in rest.items() if n != e}
        Z = min_zero_subset(N, sub, struct, workers) if sub else None
        if Z is None:
            blocks.append(rest)
            break
        # Z is minimum-cardinality hence minimal
        blocks.append(Z)
        for n in Z:
            del rest[n]
        assert frac_sum(rest) == 0
    return blocks


def solve(N, workers=4, verbose=True, log=None, presolve_cuts=None, seed_best=None):
    struct = structure(N)
    Ls, smooth, big, big_of = struct
    best = dict(seed_best) if seed_best else {}  # best minimal block found so far
    # (seed_best and all presolve cuts are recorded minimal blocks / zero-sum sets of [1,N-1])
    cuts = []  # list of dicts n->sign (zero-sum signed sets)
    if presolve_cuts:
        cuts.extend(presolve_cuts)
    it = 0
    t0 = time.time()
    ub_hist = []
    while True:
        it += 1
        m = cp_model.CpModel()
        pos = {n: m.NewBoolVar(f"p{n}") for n in range(1, N + 1)}
        neg = {n: m.NewBoolVar(f"q{n}") for n in range(1, N + 1)}
        xs = {}
        for n in range(1, N + 1):
            m.AddBoolOr([pos[n].Not(), neg[n].Not()])
            xs[n] = pos[n] - neg[n]
        add_zero_sum(m, N, xs, Ls, smooth, big, big_of)
        size = sum(pos[n] + neg[n] for n in range(1, N + 1))
        m.Add(size >= len(best) + 1)
        # symmetry: smallest chosen element has sign +
        for n in range(1, N + 1):
            m.AddBoolOr([neg[n].Not()] + [pos[k] for k in range(1, n)] + [neg[k] for k in range(1, n)])
        for Z in cuts:
            for sgn in (1, -1):
                lits = [(pos[n] if d * sgn == 1 else neg[n]) for n, d in Z.items()]
                m.AddBoolOr([l.Not() for l in lits])
        m.Maximize(size)
        s = cp_model.CpSolver()
        s.parameters.num_workers = workers
        st = s.Solve(m)
        if st == cp_model.INFEASIBLE:
            if verbose:
                print(f"N={N} it={it} master infeasible -> f(N)={len(best)}  cuts={len(cuts)} t={time.time()-t0:.1f}s", flush=True)
            break
        assert st == cp_model.OPTIMAL, s.StatusName(st)
        A = {n: (1 if s.Value(pos[n]) else -1) for n in range(1, N + 1) if s.Value(pos[n]) or s.Value(neg[n])}
        ub_hist.append(len(A))
        blocks = decompose(N, A, struct, workers)
        for Bk in blocks:
            cuts.append(Bk)
            if len(Bk) > len(best):
                best = Bk
        if verbose:
            print(f"N={N} it={it} master |A|={len(A)} blocks={[len(b) for b in blocks]} best={len(best)} cuts={len(cuts)} t={time.time()-t0:.1f}s", flush=True)
        if len(blocks) == 1:
            # master optimum is itself minimal -> optimal (and recorded)
            if verbose:
                print(f"N={N} optimum minimal at it={it}: f(N)={len(best)}", flush=True)
            break
    return len(best), best, cuts, it, time.time() - t0


if __name__ == "__main__":
    N0 = int(sys.argv[1])
    N1 = int(sys.argv[2]) if len(sys.argv) > 2 else N0
    W = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    out = sys.argv[4] if len(sys.argv) > 4 else None
    prev_cuts = []
    prev_best = None
    for N in range(N0, N1 + 1):
        # cuts valid for N-1 remain valid for N (they are zero-sum sets in [1,N-1])
        f, best, cuts, it, dt = solve(N, W, verbose=True, presolve_cuts=prev_cuts, seed_best=prev_best)
        prev_cuts = cuts
        prev_best = best
        rec = {"N": N, "f": f, "A": {str(k): v for k, v in sorted(best.items())}, "iters": it, "secs": round(dt, 2), "ncuts": len(cuts)}
        print("RESULT", json.dumps(rec), flush=True)
        if out:
            with open(out, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
