#!/bin/bash
# usage: lc_get.sh KIC FILENAME -- download one Kepler long-cadence light-curve file from MAST (one request, 55 s cap); skips a file already saved
L="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"/lightcurves; k=$(printf "%09d" "$1"); f="$L/$1/$2"
if [ -s "$f" ]; then echo "SKIP $2"; exit 0; fi
code=$(curl -sS -m 55 -o "$f.tmp" -w "%{http_code}" "https://archive.stsci.edu/missions/kepler/lightcurves/${k:0:4}/$k/$2"); rc=$?
if [ $rc -ne 0 ] || [ "$code" != "200" ] || [ "$(head -c 6 "$f.tmp")" != "SIMPLE" ]; then echo "FAIL $2 rc=$rc http=$code"; rm -f "$f.tmp"; exit 1; fi
mv "$f.tmp" "$f"; echo "OK $2 $(wc -c < "$f") bytes"
