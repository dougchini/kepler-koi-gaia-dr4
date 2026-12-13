#!/bin/bash
# usage: koi5833_rv_query.sh -- ONE VizieR (Harvard mirror) request, 55 s cap: APOGEE DR17 visits (III/286/allvis) and LAMOST DR11
# velocity tables (V/162: dr11sl low-resolution AFGK, dr11ml low-resolution M, dr11al low-resolution A, dr11sm medium-resolution)
# around the 19 Gaia orbit stars (orbit_geometry.csv; KIC J2000 positions from gaia_queries/full_match.csv).
# The mirror takes no list of cone centres, so the request ORs 19 boxes of +-5 arcsec as comma-separated RA and Dec ranges;
# RA and Dec ranges are ORed separately, so koi5833_rv_search.py keeps only rows within 3 arcsec of one of the stars.
# Resumable: does nothing if the result is saved.
D="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; out="$D/other_queries/viz_rv_orbit19.tsv"
if [ -s "$out" ]; then echo "SKIP: $out already saved"; exit 0; fi
read ra de < <(python3 -I -c "
import sys, numpy as np, pandas as pd
D=sys.argv[1]; g=pd.read_csv(D+'/orbit_geometry.csv'); m=pd.read_csv(D+'/gaia_queries/full_match.csv'); m=m[m.kic.isin(g.kic)].sort_values('kic')
h=5/3600; ra=','.join(f'{r-h/np.cos(np.radians(d)):.5f}..{r+h/np.cos(np.radians(d)):.5f}' for r,d in zip(m.kra,m.kdec)); de=','.join(f'{d-h:.5f}..{d+h:.5f}' for d in m.kdec)
print(ra, de)" "$D")
code=$(curl -sS -m 55 -o "$out" -w "%{http_code}" "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=III/286/allvis,V/162/dr11sl,V/162/dr11ml,V/162/dr11al,V/162/dr11sm&RAJ2000=$ra&DEJ2000=$de&-out.all&-out.max=5000")
echo "http=$code $(wc -c < "$out") bytes; tables: $(grep -c '^#Table' "$out"); errors: $(grep -c 'Error' "$out")"
