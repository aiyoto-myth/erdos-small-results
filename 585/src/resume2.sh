#!/bin/bash
# Resume ladder B after the level-12 verifiers were killed by the memory cap
# (old verify_cert.py kept every graph name in memory). L12.g6 was already complete.
set -euo pipefail
SRC=$(cd "$(dirname "$0")" && pwd)
cd "$1"
vp=()
for f in part_??; do python3 "$SRC/verify_cert.py" < $f.cert > $f.vlog & vp+=($!); done
for p in "${vp[@]}"; do wait $p || { echo "verify failed"; exit 1; }; done
cat part_??.vlog | awk '/^valid/{v+=$2; i+=$4; m+=$6} END{print "valid "v" invalid "i" missing "m}' > certcheck12.log
awk -v n=12 '{c+=$6; b+=$8; g+=$10} END{print "n="n" candidates="c" bad="b" good="g}' ext12.log | tr -d ',' >> summary.txt
echo "n=12 classes=$(wc -l < L12.g6) certcheck: $(cat certcheck12.log)" >> summary.txt
rm -f part_*
echo "level 12 done $(date -u +%T)"
