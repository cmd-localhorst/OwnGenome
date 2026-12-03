#!/bin/sh
mkdir -p tmp && EK=$(command -v eKLIPse.py) && {
  python3 "$EK" -out /out -tmp /out/tmp --test
} > eklipse.log 2>&1
tail -n 30 eklipse.log
find /out -name eKLIPse_deletions.csv > csv.txt
