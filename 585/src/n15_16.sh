#!/bin/bash
# Classification of extremal graphs for n = 15 and the case n = 16 (54 edges).
# Needs: lad/ (ladder A, complete to n = 14) and lad2/L12.g6 (= L_12(32), ladder B).
# See REPORT.md section 5 for why each restriction is sound.
set -euo pipefail
SRC=$(cd "$(dirname "$0")" && pwd)
W=$1; PAR=${2:-4}
cd "$W"
X="$SRC/e585x"; V="python3 $SRC/verify_cert.py"

run_par() {   # run_par INPUT OUTPUT TAG -- extend args...
  local in=$1 out=$2 tag=$3; shift 4
  for ((i=0;i<PAR;i++)); do : > $(printf ${tag}_%02d $i); done
  awk -v P=$PAR -v T=$tag '{print > sprintf("%s_%02d", T, NR%P)}' $in
  local pids=()
  for f in ${tag}_??; do "$X" extend "$@" -c $f.cert < $f > $f.out 2> $f.log & pids+=($!); done
  for p in "${pids[@]}"; do wait $p || { echo "part failed"; exit 1; }; done
  cat ${tag}_??.out | LC_ALL=C sort -u > $out
  cat ${tag}_??.log > $tag.log
  pids=()
  for f in ${tag}_??; do $V < $f.cert > $f.vlog & pids+=($!); done
  for p in "${pids[@]}"; do wait $p || { echo "verify failed"; exit 1; }; done
  cat ${tag}_??.vlog | awk '/^valid/{v+=$2; i+=$4} END{print "valid "v" invalid "i}' > $tag.certcheck
  rm -f ${tag}_??*
  echo "$tag: $(awk '{c+=$6; b+=$8; g+=$10; f+=$12} END{print "candidates "c" bad "b" good "g" filtered "f}' $tag.log | tr -d ,) | kept $(wc -l < $out) | certs $(cat $tag.certcheck)"
}

# 0. verify the level-12 certificates of ladder B (left over from the killed job)
if [ -f lad2/part_00.cert ]; then
  pids=()
  for f in lad2/part_??; do [ -f $f.cert ] && { $V < $f.cert > $f.vlog & pids+=($!); }; done
  for p in "${pids[@]}"; do wait $p || { echo "verify failed"; exit 1; }; done
  cat lad2/part_??.vlog | awk '/^valid/{v+=$2; i+=$4} END{print "valid "v" invalid "i}' > lad2/certcheck12.log
  echo "L12(32): $(awk '{c+=$6; b+=$8; g+=$10} END{print "candidates "c" bad "b" good "g}' lad2/ext12.log | tr -d ,) | classes $(wc -l < lad2/L12.g6) | certs $(cat lad2/certcheck12.log)"
  rm -f lad2/part_*
fi

[ -f lad2/L12.g6 ] || zcat lad2/L12.g6.gz > lad2/L12.g6
# 1. Q37: 13 vertices, exactly 37 edges, min degree >= 4, sum max(0, 6 - deg) <= 10
run_par lad2/L12.g6 Q37.g6 q37 -- 37 -x 37 -r 6 10
# 2. pair: G = Q + two adjacent degree-6 vertices (15 vertices, 48 edges, min degree 6)
"$X" pair 13 37 6 -c p15.cert < Q37.g6 > P15.g6 2> p15.log
echo "pair 13 37 6: $(cat p15.log) | certs $($V < p15.cert)"
# 3. H43: 14 vertices, exactly 43 edges, min degree >= 4
python3 "$SRC/edgefilter.py" 38 39 < lad/L13.g6 > L13_3839.g6
cat Q37.g6 L13_3839.g6 > H43_in.g6
run_par H43_in.g6 H43.g6 h43 -- 43 -x 43 -r 6 99
# 4. all good graphs on 15 vertices with >= 48 edges
cat H43.g6 lad/L14.g6 > E15_in.g6
run_par E15_in.g6 E15a.g6 e15 -- 48
cat E15a.g6 P15.g6 | "${LABELG:-labelg}" -q | LC_ALL=C sort -u > L15_48.g6
echo "n=15 good graphs with >= 48 edges: $(wc -l < L15_48.g6); edge counts: $(python3 "$SRC/edgedist.py" < L15_48.g6)"
# 5. n = 16, 54 edges: min degree 6, G - v has 48 edges
run_par L15_48.g6 L16_54.g6 e16 -- 54
echo "n=16 good graphs with >= 54 edges: $(wc -l < L16_54.g6)"
echo "done $(date -u +%T)"
