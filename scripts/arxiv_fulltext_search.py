"""Search the full text of an arXiv paper for every star on our lists.

Lists: the 9 narrow-window KOIs of tier2.csv and the 19 orbit stars of the 113-star run (results.csv rows with a
light-curve folder under lightcurves/). Names searched per star: KIC number, every KOI on the star (tier1.csv), its
Kepler- name, Gaia DR4 source ids (orbit, velocity-orbit and results.csv ids). One row per star and term group.

Usage: python -I scripts/arxiv_fulltext_search.py ROOT TEXFILE OUTCSV
"""
import os
import re
import sys

import pandas as pd

root, texf, outf = sys.argv[1:4]
t2 = pd.read_csv(os.path.join(root, 'tier2.csv'), dtype=str)
t1 = pd.read_csv(os.path.join(root, 'tier1.csv'), dtype=str)
res = pd.read_csv(os.path.join(root, 'results.csv'), dtype=str)
lcs = set(os.listdir(os.path.join(root, 'lightcurves')))

stars = {}
for _, r in t2[t2.period_match == 'narrow'].iterrows():
    stars.setdefault(r.kepid, {'list': set(), 'gaia': set()})
    stars[r.kepid]['list'].add('narrow-window KOI')
    stars[r.kepid]['gaia'].add(r.source_id)
for _, r in res[res.kic.isin(lcs)].iterrows():
    stars.setdefault(r.kic, {'list': set(), 'gaia': set()})
    stars[r.kic]['list'].add('113-star orbit star')
    stars[r.kic]['gaia'].add(r.gaia_dr4_source_id)

text = open(texf, errors='replace').read()
flat = re.sub(r'\s+', ' ', text)
rows = []
for kic, d in stars.items():
    sub = t1[t1.kepid == kic]
    kois = sorted(set(sub.kepoi_name.dropna()))
    kep = sorted(set(sub.kepler_name.dropna()))
    for c in ('orbit_source_id', 'velocity_orbit_source_id', 'eclipsing_binary_source_id'):
        d['gaia'] |= set(sub[c].dropna())
    pats = [('KIC', r'(?<!\d)' + kic + r'(?!\d)')]
    for k in kois:
        n = str(int(k[1:6]))
        pats.append(('KOI', r'KOI[\s~\-]*0*' + n + r'(?!\d)'))
        pats.append(('KOI', re.escape(k[:6]) + r'(?!\d)'))
    for k in kep:
        pats.append(('Kepler name', re.escape(k.split()[0]) + r'(?!\d)'))
    for g in sorted(d['gaia']):
        pats.append(('Gaia DR4 id', g))
    hits = []
    for kind, p in pats:
        for m in re.finditer(p, flat):
            hits.append((kind, m.start(), flat[max(0, m.start() - 80):m.end() + 80]))
    rows.append({'kepid': kic, 'lists': '; '.join(sorted(d['list'])), 'kois': ' '.join(kois),
                 'kepler_name': ' '.join(kep), 'gaia_dr4_ids': ' '.join(sorted(d['gaia'])),
                 'n_hits': len(hits), 'hit_kinds': ' '.join(sorted(set(h[0] for h in hits))),
                 'first_context': hits[0][2] if hits else ''})
out = pd.DataFrame(rows).sort_values(['lists', 'kepid'])
out.to_csv(outf, index=False)
print(out[['kepid', 'lists', 'kois', 'kepler_name', 'n_hits', 'hit_kinds']].to_string(index=False))
