#!/bin/bash
# run in the folder where the output should be saved


OUT="all_scripts_dump.txt"
: > "$OUT"   # truncate if exists

# for f in 0*.sh 1*.sh *.R; do
# for f in 0*.* 0*.*; do
for f in 0*.*; do
  if [[ -f "$f" ]]; then
    echo "########## BEGIN FILE: $f ##########" >> "$OUT"
    cat "$f" >> "$OUT"
    echo -e "\n########## END FILE: $f ##########\n" >> "$OUT"
  fi
done

echo "[OK] Wrote $OUT"
