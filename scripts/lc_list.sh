#!/bin/bash
# usage: lc_list.sh KIC -- save the MAST directory listing of one star's Kepler light-curve files (one request, 50 s cap)
L="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"/lightcurves; k=$(printf "%09d" "$1"); mkdir -p "$L/$1"
code=$(curl -sS -m 50 -o "$L/$1/listing.html" -w "%{http_code}" "https://archive.stsci.edu/missions/kepler/lightcurves/${k:0:4}/$k/")
grep -o "kplr${k}-[0-9]*_llc\.fits" "$L/$1/listing.html" | sort -u > "$L/$1/files.txt"
echo "KIC $1 http=$code long-cadence files: $(wc -l < "$L/$1/files.txt")"
