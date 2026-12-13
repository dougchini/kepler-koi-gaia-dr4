"""Pick the Gaia DR4 counterpart of every KIC star from the batched 5-arcsec position match (full_cone_*.csv).
Gaia positions (epoch 2017.5) are moved back to the KIC epoch (taken as 2000.0) with Gaia proper motions before comparing.
Left-joins from the star list: every star gets exactly one row; a star with no Gaia source within 5 arcsec gets match_quality 'none'.
usage: python3 -I match_full.py <project_dir>"""
import sys, numpy as np, pandas as pd
OUT = sys.argv[1]; Q = OUT + '/gaia_queries'; KIC_EPOCH = 2000.0
stars = pd.read_csv(OUT + '/stars_merged.csv')[['kic']]; pos = pd.read_csv(Q + '/kic_positions.csv')
import glob
cone = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(Q + '/full_cone_[0-9]*.csv'))]).drop_duplicates('source_id')
# the cone jobs return Gaia sources only; attach each to the KIC star(s) whose 5-arcsec circle contains it
g = pos.rename(columns={'ra': 'kra', 'dec': 'kdec'}).merge(cone, how='cross')
g = g[3600 * np.hypot((g.ra - g.kra) * np.cos(np.radians(g.kdec)), g.dec - g.kdec) < 5.01].reset_index(drop=True)
assert set(g.source_id) == set(cone.source_id), 'a returned Gaia source is not within 5 arcsec of any star'
dt = g.ref_epoch - KIC_EPOCH
ra0 = g.ra - g.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.radians(g.dec)); dec0 = g.dec - g.pmdec.fillna(0) * dt / 3.6e6
sep = lambda ra, dec: 3600 * np.hypot((ra - g.kra) * np.cos(np.radians(g.kdec)), dec - g.kdec)
g['sep_kic_epoch_arcsec'] = sep(ra0, dec0); g['sep_2017_arcsec'] = sep(g.ra, g.dec)
g['dmag_g_minus_kp'] = g.phot_g_mean_mag - g.kepmag
rows = []
for k, c in g.groupby('kic'):
    c = c.sort_values('sep_kic_epoch_arcsec').reset_index(drop=True); best = c.iloc[0].to_dict()
    best['n_gaia_within_5arcsec'] = len(c)
    if len(c) > 1:
        o = c.iloc[1:].assign(d=lambda x: 3600 * np.hypot((x.ra - c.ra[0]) * np.cos(np.radians(c.dec[0])), x.dec - c.dec[0])).sort_values('d').iloc[0]
        best['nearest_neighbour_arcsec'] = round(o.d, 2); best['nearest_neighbour_dG'] = round(o.phot_g_mean_mag - c.phot_g_mean_mag[0], 2)
    ok = (best['sep_kic_epoch_arcsec'] < 1.0 and abs(best['dmag_g_minus_kp']) < 0.5
          and (len(c) == 1 or c.sep_kic_epoch_arcsec[1] > 2 * best['sep_kic_epoch_arcsec'] + 0.3 or c.phot_g_mean_mag[1] > best['phot_g_mean_mag'] + 2))
    best['match_quality'] = 'secure' if ok else 'CHECK'
    rows.append(best)
m = stars.merge(pd.DataFrame(rows), on='kic', how='left')
m['match_quality'] = m.match_quality.fillna('none'); m['source_id'] = m.source_id.astype('Int64')
assert len(m) == len(stars) and m.kic.is_unique
assert m.source_id.dropna().is_unique, 'two stars matched to the same Gaia source'
m.to_csv(Q + '/full_match.csv', index=False)
print(m.match_quality.value_counts().to_string())
print(m[m.match_quality != 'secure'][['kic', 'source_id', 'sep_kic_epoch_arcsec', 'dmag_g_minus_kp', 'n_gaia_within_5arcsec', 'nearest_neighbour_arcsec', 'nearest_neighbour_dG', 'match_quality']].to_string(index=False))
print('separation at KIC epoch: median %.2f", max %.2f" | |G-Kp| max %.2f' % (m.sep_kic_epoch_arcsec.median(), m.sep_kic_epoch_arcsec.max(), m.dmag_g_minus_kp.abs().max()))
open(Q + '/full_ids.txt', 'w').write(','.join(str(i) for i in m.source_id.dropna()))
