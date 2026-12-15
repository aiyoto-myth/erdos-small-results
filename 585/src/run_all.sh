#!/bin/bash
# Erdos #585: reproduce everything in REPORT.md.  Run from ~/math_scavenge/erdos/585/work.
# Heavy steps (the ladders) take hours; run them on a multi-core machine.
set -euo pipefail
SRC=$(cd "$(dirname "$0")" && pwd)
NA=~/math_scavenge/tools/dl/nauty2_8_9          # nauty 2.8.9 source/build dir
G=${NAUTY_BIN:-/usr/local/bin}   # directory with nauty geng, labelg
gcc -O3 -march=native -Wall -o "$SRC/e585x" "$SRC/e585x.c" -I$NA $NA/nauty.a

# 0. checker vs independent brute force (all graphs n <= 8)
for n in 5 6 7 8; do
  $G/geng -q $n > all$n.g6
  "$SRC/e585x" check < all$n.g6 | cut -d' ' -f1,2 > c$n
  python3 "$SRC/ref_check.py" < all$n.g6 > r$n
  echo "n=$n differences: $(diff c$n r$n | wc -l)"
done

# 1. ladder A (t_11..t_14 = 28,33,38,44): a(n) and extremal counts for n <= 14
bash "$SRC/ladder.sh" lad 14 4
# 2. ladder B up to n = 12 only (t_11, t_12 = 27, 32): L_12(32), needed for n = 15, 16
mkdir -p lad2 && cp lad/L10.g6 lad2/
TLIST="x 0 1 2 4 6 9 12 15 19 23 27 32 37 43" bash "$SRC/ladder2.sh" lad2 12 4 11

# 3. a(15) <= 48
#  (i) min degree 5: extend the 44-edge graphs on 14 vertices
"$SRC/e585x" extend 49 -c ext15_49.cert < lad/L14.g6 > ext15_49.good
python3 "$SRC/verify_cert.py" < ext15_49.cert
#  (ii-A) two adjacent degree-6 vertices: Q = G - v - w is a good 13-vertex 38-edge graph
python3 "$SRC/edgefilter.py" 38 < lad/L13.g6 > L13_38.g6
"$SRC/e585x" pair 13 38 6 -c pairA.cert < L13_38.g6 > pairA.good
python3 "$SRC/verify_cert.py" < pairA.cert
#  (ii-B) degree-6 vertices independent: |I| = 7 or 8, bipartite part already bad
python3 "$SRC/caseB_gen.py"  | $G/labelg -q | LC_ALL=C sort -u > caseB_bip.g6
python3 "$SRC/caseB8_gen.py" | $G/labelg -q | LC_ALL=C sort -u > caseB8_bip.g6
for f in caseB_bip caseB8_bip; do
  "$SRC/e585x" check < $f.g6 > $f.res
  grep bad $f.res | awk '{print $1,$3,$4}' | python3 "$SRC/verify_cert.py" $f.g6
done

# 4.+5. all good graphs on 15 vertices with 48 edges (65 classes) and n = 16 with 54 edges (none)
#    (restricted extensions, see REPORT.md section 5)
bash "$SRC/n15_16.sh" . 4
