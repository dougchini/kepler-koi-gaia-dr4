"""Pick the Gaia DR4 counterpart of each pilot KIC star from its cone-search result.
Gaia positions (epoch 2017.5) are moved back to the KIC epoch (~2000) with Gaia proper motions before comparing."""
import sys, glob, os, re, math
import pandas as pd, numpy as np
S = sys.argv[1]; KIC_EPOCH = 2000.0
kic = {}
for f in glob.glob(S + '/dl_kic/kic_[0-9]*.tsv'):
    for l in open(f):
        if l.startswith('#') or not re.match(r'\s*\d+\t', l): continue
        p = [x.strip() for x in l.rstrip('\n').split('\t')]
        kic[int(p[0])] = dict(ra=float(p[1]), dec=float(p[2]), kepmag=float(p[5]))
out = []
for k, v in sorted(kic.items()):
    g = pd.read_csv(f'{S}/gaia/cone_{k}.csv')
    dt = g.ref_epoch - KIC_EPOCH
    pmra = g.pmra.fillna(0); pmdec = g.pmdec.fillna(0)
    ra0 = g.ra - pmra * dt / 3.6e6 / np.cos(np.radians(g.dec)); dec0 = g.dec - pmdec * dt / 3.6e6
    sep = lambda ra, dec: 3600 * np.hypot((ra - v['ra']) * np.cos(np.radians(v['dec'])), dec - v['dec'])
    g['sep_kic_epoch_arcsec'] = sep(ra0, dec0); g['sep_2017_arcsec'] = sep(g.ra, g.dec)
    g['dmag_g_minus_kp'] = g.phot_g_mean_mag - v['kepmag']
    g = g.sort_values('sep_kic_epoch_arcsec').reset_index(drop=True)
    best = g.iloc[0]
    others = g.iloc[1:]
    print(f"KIC {k}  Kp={v['kepmag']:.2f}  sources within 5\": {len(g)}")
    for _, r in g.iterrows():
        print(f"   {int(r.source_id)}  G={r.phot_g_mean_mag:.2f}  sep@2000={r.sep_kic_epoch_arcsec:.2f}\"  sep@2017.5={r.sep_2017_arcsec:.2f}\"  G-Kp={r.dmag_g_minus_kp:+.2f}  plx={r.parallax:.3f}  ruwe={r.ruwe}")
    row = best.to_dict(); row['kic'] = k; row['kepmag'] = v['kepmag']; row['n_gaia_within_5arcsec'] = len(g)
    if len(others):
        o = others.assign(d=3600*np.hypot((others.ra-best.ra)*np.cos(np.radians(best.dec)), others.dec-best.dec)).sort_values('d').iloc[0]
        row['nearest_neighbour_arcsec'] = round(o.d, 2); row['nearest_neighbour_dG'] = round(o.phot_g_mean_mag - best.phot_g_mean_mag, 2)
    ok = best.sep_kic_epoch_arcsec < 1.0 and abs(best.dmag_g_minus_kp) < 0.5 and (len(g) == 1 or g.iloc[1].sep_kic_epoch_arcsec > 2 * best.sep_kic_epoch_arcsec + 0.3 or g.iloc[1].phot_g_mean_mag > best.phot_g_mean_mag + 2)
    row['match_quality'] = 'secure' if ok else 'CHECK'
    out.append(row)
m = pd.DataFrame(out); m['source_id'] = m.source_id.astype('int64')
m.to_csv(S + '/gaia/pilot_match.csv', index=False)
print(m[['kic', 'source_id', 'sep_kic_epoch_arcsec', 'dmag_g_minus_kp', 'n_gaia_within_5arcsec', 'match_quality']].to_string(index=False))
print('ids:', ','.join(str(i) for i in m.source_id))
