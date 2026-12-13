#!/bin/bash
# usage: tier3_lc_get.sh KIC [KIC ...] -- MAST listing and every Kepler long-cadence light-curve file of each star, into
# cache/tier3/lightcurves/<kic>/ (ignored by git; re-downloadable). One request per file, 55 s cap; files already saved are skipped.
L="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"/cache/tier3/lightcurves
for kic in "$@"; do
  k=$(printf "%09d" "$kic"); d="$L/$kic"; mkdir -p "$d"; u="https://archive.stsci.edu/missions/kepler/lightcurves/${k:0:4}/$k"
  [ -s "$d/files.txt" ] || { curl -sS -m 50 -o "$d/listing.html" "$u/"; grep -o "kplr${k}-[0-9]*_llc\.fits" "$d/listing.html" | sort -u > "$d/files.txt"; }
  ok=0; fail=0
  while read -r f; do
    [ -s "$d/$f" ] && { ok=$((ok+1)); continue; }
    code=$(curl -sS -m 55 -o "$d/$f.tmp" -w "%{http_code}" "$u/$f"); rc=$?
    if [ $rc -eq 0 ] && [ "$code" = "200" ] && [ "$(head -c 6 "$d/$f.tmp")" = "SIMPLE" ]; then mv "$d/$f.tmp" "$d/$f"; ok=$((ok+1)); else rm -f "$d/$f.tmp"; fail=$((fail+1)); fi
  done < "$d/files.txt"
  echo "KIC $kic: $(wc -l < "$d/files.txt") files listed, $ok saved, $fail failed"
done
