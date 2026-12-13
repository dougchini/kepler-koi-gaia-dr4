"""KOI entries (NASA Exoplanet Archive, cumulative table), DR25 threshold-crossing events (same archive) and Kepler Eclipsing
Binary Catalog entries (Kirk+ 2016, VizieR copy J/AJ/151/68 of 2016 Aug 18; the Exoplanet Archive holds no eclipsing-binary table)
for every star of stars_merged.csv.  Nothing is fetched here; inputs are the saved query results other_queries/nea_koi_all.csv,
nea_tce_all.csv and viz_keb_all.tsv, each one request for all stars.  Writes other_queries/koi_eb.csv, one row per star:
'none' / 'not listed' means the star was looked up and has no entry.
usage: python3 -I koi_eb.py <project_dir>"""
import sys, pandas as pd
OUT = sys.argv[1]; O = OUT + '/other_queries'
kics = sorted(pd.read_csv(OUT + '/stars_merged.csv').kic)
asked = {int(x) for x in open(O + '/kic_all.txt').read().split(',')}
assert set(kics) <= asked, 'a star of stars_merged.csv was not in the archive requests: rerun the three queries'
koi = pd.read_csv(O + '/nea_koi_all.csv').sort_values('kepoi_name'); tce = pd.read_csv(O + '/nea_tce_all.csv').sort_values(['kepid', 'tce_plnt_num'])
eb = [l.split('\t') for l in open(O + '/viz_keb_all.tsv') if l.strip() and not l.startswith('#')]
eb = pd.DataFrame([(int(r[0]), float(r[1]), r[3].strip()) for r in eb if r[0].strip().isdigit()], columns=['kic', 'per', 'morph']).sort_values(['kic', 'per'])
FLAGS = (('koi_fpflag_nt', 'not transit-like'), ('koi_fpflag_ss', 'stellar eclipse'), ('koi_fpflag_co', 'centroid offset'), ('koi_fpflag_ec', 'ephemeris match'))
rows = []
for k in kics:
    kk = koi[koi.kepid == k]; tt = tce[tce.kepid == k]; ee = eb[eb.kic == k]; ent = []
    for x in kk.itertuples():
        fl = [lab for col, lab in FLAGS if getattr(x, col) == 1]
        ent.append(f'{x.kepoi_name} {x.koi_disposition}' + (f' (flags: {", ".join(fl)})' if fl else '') + f', P={x.koi_period:.6g} d, epoch BKJD {x.koi_time0bk:.2f}' + (f', depth {x.koi_depth:.0f} ppm' if pd.notna(x.koi_depth) else '')
                   + (f', {int(x.koi_num_transits)} transits' if pd.notna(x.koi_num_transits) else '') + (f', score {x.koi_score:.2f}' if pd.notna(x.koi_score) else ''))
    rows.append(dict(kic=k, koi_entry=' | '.join(ent) if ent else 'none',
                     dr25_tce=' | '.join(f'TCE {int(x.tce_plnt_num)}: P={x.tce_period:.6g} d, SNR {x.tce_model_snr:.1f}' for x in tt.itertuples()) if len(tt) else 'none',
                     kepler_eb_catalogue='listed: ' + ' | '.join(f'P={x.per:.6g} d, morphology {x.morph}' for x in ee.itertuples()) if len(ee) else 'not listed'))
t = pd.DataFrame(rows); assert len(t) == len(kics) and t.kic.is_unique
t.to_csv(O + '/koi_eb.csv', index=False); print(t.to_csv(index=False), end='')
