#!/bin/bash
# usage: kic1.sh KIC  -- one VizieR (Harvard mirror) lookup of a KIC star, 50 s cap
d=/tmp/claude-0/s/981923601787/scratchpad/dl_kic
code=$(curl -sS -m 50 -o "$d/kic_$1.tsv" -w "%{http_code}" "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=V/133/kic&-out=KIC,RAJ2000,DEJ2000,pmRA,pmDE,kepmag,Teff,logg&-out.max=5&KIC=$1")
row=$(grep -v "^#" "$d/kic_$1.tsv" | grep -E "^ *$1" | head -1)
if [ -n "$row" ]; then echo "OK $row"; else echo "FAIL http=$code $(grep -i error "$d/kic_$1.tsv" | head -1)"; fi
