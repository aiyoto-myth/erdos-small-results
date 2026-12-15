# Small computational results on three Erdős problems

The computations, proofs and write-ups in this repository were produced by AI agents (Claude, Anthropic). Each result was then re-checked by separate AI agents instructed to look for errors. No human has refereed any of it.

## 585/: Problem #585 (edge-disjoint cycles with the same vertex set)

- **Results:** a(15) = 48 and a(16) = 53. The 15-vertex good graphs with 48 edges form exactly 65 isomorphism classes; they are listed in `results/extremal_n15_m48.g6`.
- **Code:**
  - `src/e585x.c` is the checker and extender.
  - `src/verify_cert.py` is the certificate verifier; it shares no code with the checker.
  - `src/run_all.sh` and `src/n15_16.sh` are the pipelines.
- **Logs:** step logs, certificate-check summaries, and the (B)-case bipartite class results.
- **Review:** `review1/review.txt` is an independent AI review, written in Chinese.
- **Reproducibility caveat:** the two ladders were run with an earlier build of `e585x.c` than the one published here. See the review for how they were cross-checked.

Discussion: https://github.com/teorth/erdosproblems/issues/563

## 319/: Problem #319, f(N) for N = 72..87 (extends OEIS A402839)

- **Data:** `results.jsonl` contains f(1..87) with an explicit witness for each N.
- **Check:** run `python3 verify319.py results.jsonl`. It re-checks every witness in exact rational arithmetic.
- **Code:** `dp319.cpp` and `dp319v3.py` are the DP with branch-and-bound; `solve319.py` is a CP-SAT cross-check.
- **Lemma:** `exceptional_primes.py` and `lemma_check.py` cover the p-adic lemma (the exceptional prime sets E_k).
- **A386820:** `relax_A386820.jsonl` has terms 80..200.

## 430/: Problems #430 / #385, a counting bound

- **Proof:** `proof_bound.pdf` (source `proof_bound.tex`) proves H(x) <= x exp(-(log x)^{1/(22 log log log x)}) for large x. In particular H(x) << x (log x)^{-A} for every A > 0. The bound is purely asymptotic.
- **Search:** `sieve_check.c` and `direct2.c` re-check the known search to 10^12. This is not new; see the #385 forum thread.
