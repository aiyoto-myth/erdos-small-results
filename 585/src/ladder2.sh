#!/bin/bash
# Certified vertex-extension ladder. Usage: ladder.sh WORKDIR NMAX [PAR]
# Level L_n = all good graphs on n vertices with >= t_n edges (up to isomorphism).
set -euo pipefail
W=$1; NMAX=$2; PAR=${3:-4}; START=${4:-2}
SRC=$(cd "$(dirname "$0")" && pwd)
T=(${TLIST:-x 0 1 2 4 6 9 12 15 19 23 28 33 38 44 49})
mkdir -p "$W"; cd "$W"
# check threshold condition t_{n-1} <= t_n - floor(2 t_n / n)
for ((n=2;n<=NMAX;n++)); do
  t=${T[$n]}; p=${T[$((n-1))]}
  if (( p > t - (2*t)/n )); then echo "threshold condition fails at n=$n"; exit 1; fi
done
[ "$START" = 2 ] && echo "@" > L1.g6
for ((n=START;n<=NMAX;n++)); do
  t=${T[$n]}
  rm -f part_* 
  for ((i=0;i<PAR;i++)); do : > $(printf part_%02d $i); done
  awk -v P=$PAR '{print > sprintf("part_%02d", NR%P)}' L$((n-1)).g6
  pids=()
  for f in part_??; do
    "$SRC/e585x" extend $t -c $f.cert < $f > $f.out 2> $f.log & pids+=($!)
  done
  for p in "${pids[@]}"; do wait $p || { echo "part failed"; exit 1; }; done
  cat part_??.out | LC_ALL=C sort -u > L$n.g6
  cat part_??.log > ext$n.log
  # independent verification of every rejection certificate (in parallel, then deleted)
  vp=()
  for f in part_??; do python3 "$SRC/verify_cert.py" < $f.cert > $f.vlog & vp+=($!); done
  for p in "${vp[@]}"; do wait $p || { echo "verify failed"; exit 1; }; done
  cat part_??.vlog | awk '/^valid/{v+=$2; i+=$4; m+=$6} END{print "valid "v" invalid "i" missing "m}' > certcheck$n.log
  awk -v n=$n '{c+=$6; b+=$8; g+=$10} END{gsub(",","");print "n="n" candidates="c" bad="b" good="g}' ext$n.log | tr -d ',' >> summary.txt
  echo "n=$n classes=$(wc -l < L$n.g6) certcheck: $(cat certcheck$n.log)" >> summary.txt
  rm -f part_* 
  echo "level $n done $(date -u +%T)"
done
