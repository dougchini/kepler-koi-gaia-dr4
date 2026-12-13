"""Bulk run, Tier 1: period match for every KOI on the stars that the archive filter returned.

usage: python3 -I scripts/tier1.py <repo_root>

Inputs: cache/archive_filter/nea_cumulative_koi.csv and archive_filter_matches/*.csv (archive_filter.py),
other_queries/lissauer23/Table_1.txt (Lissauer et al. 2023, Table 1). One Gaia query (saved under
cache/tier1/): every Gaia DR4 source within 5 arcsec of each matched star, through one TAP upload of
the star positions, cut first by source_id ranges (level-10 HEALPix) as in archive_filter.py.

Writes
  tier1_gaia_sources.csv  one row per matched (star, Gaia source): motion-corrected separation,
                          G - Kp, match_quality.
  tier1.csv               one row per KOI on a matched star: NASA disposition, Lissauer+ 2023 status,
                          Kepler period, and per Gaia table the period, error, ratio, z and a label;
                          then an overall label.

Separation and match_quality, as in the 113-star run (scripts/match_full.py): Gaia positions
(ref_epoch) are moved back to the KIC epoch (2000.0) with Gaia proper motions;
dmag_g_minus_kp = G - Kp (Kp from the KOI table). The star's counterpart is the Gaia source
nearest at the KIC epoch; it is 'secure' if it lies within 1 arcsec, |G - Kp| < 0.5, and it is
alone within 5 arcsec or the next source is farther than 2 x its separation + 0.3 arcsec or more
than 2 mag fainter; otherwise 'CHECK'. A matched Gaia source that is not the counterpart (a
neighbour within 5 arcsec) is 'CHECK' with is_counterpart False.

Period labels, per (KOI, Gaia solution). Kepler error = mean of |koi_period_err1|, |koi_period_err2|;
Gaia error = period_error (eclipsing binaries: P = 1/frequency, error = frequency_error/frequency^2).
For target t in 1, 1/2, 2: z_t = |P_kepler - t P_gaia| / sqrt(err_kepler^2 + (t err_gaia)^2).
  'same period'  z_1 <= 3   (eclipsing-binary table: or |P_kepler/P_gaia - 1| < 1%), and the 3-sigma
                 window is narrow: 6 err_gaia / P_gaia <= 0.25 (as results.py: CHANCE_MAX)
  'period not constrained'  the same-period test passes but the window is wider than that
                 (half, double, third and triple are then not tested)
  'half'         the same test at t = 1/2 (Kepler period half Gaia's)
  'double'       the same test at t = 2
  'third'        the same test at t = 1/3 (Kepler period a third of Gaia's; added 7 December 2026)
  'triple'       the same test at t = 3 (added 7 December 2026)
  'different period' otherwise.
A missing error counts as zero; with both missing only the 1% rule can pass (eclipsing binaries).
Where a table has several solutions for a KOI, the best label is kept (same > half > double > third >
triple > not constrained > different), then the smallest z. The overall label is the best over the three tables.
ratio = P_kepler / P_gaia; z is z_1, or z_t of the label's target for 'half', 'double', 'third' and 'triple'.
"""
import csv, math, os, sys
import numpy as np, pandas as pd

ROOT = os.path.abspath(sys.argv[1])
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
import archive_filter as AF                    # TAP helper and source_id ranges (nothing runs on import)

C = os.path.join(ROOT, 'cache', 'tier1'); os.makedirs(C, exist_ok=True)
AF.C = C
TABLES = ['orbit', 'velocity_orbit', 'eclipsing_binary']
KIC_EPOCH = 2000.0
LABELS = ['same period', 'half', 'double', 'third', 'triple', 'period not constrained', 'different period']
WINDOW_MAX = 0.25        # results.py CHANCE_MAX: a period match counts only if 6 sigma_gaia / P_gaia <= this
TARGET = {'same period': 1.0, 'half': 0.5, 'double': 2.0, 'third': 1/3, 'triple': 3.0}

# ---------------- inputs ----------------
koi = pd.read_csv(os.path.join(ROOT, 'cache', 'archive_filter', 'nea_cumulative_koi.csv'))
match = {t: pd.read_csv(os.path.join(ROOT, 'archive_filter_matches', f'match_{t}.csv')) for t in TABLES}
kepids = sorted(set().union(*[set(m.kepid) for m in match.values()]))
koi = koi[koi.kepid.isin(kepids)].sort_values('kepoi_name').reset_index(drop=True)
star = koi.groupby('kepid').first()[['ra', 'dec', 'koi_kepmag']]


def lissauer(path):
    """Fixed-width Table 1 (bytes per the file's own description): KIC 1-8, KOI 10-16, Period 33-46, Status 548-551."""
    rows = []
    for line in open(path):
        if len(line) < 551 or not line[:8].strip().isdigit():
            continue
        rows.append(dict(kepid=int(line[0:8]), kepoi_name=f'K{float(line[9:16]):08.2f}',
                         l23_period_d=float(line[32:46]), l23_status=line[547:551].strip()))
    return pd.DataFrame(rows)


L = lissauer(os.path.join(ROOT, 'other_queries', 'lissauer23', 'Table_1.txt'))
assert L.kepoi_name.is_unique

# ---------------- Gaia sources within 5 arcsec of each matched star (one upload) ----------------
stars = {int(k): (float(r.ra), float(r.dec)) for k, r in star.iterrows()}
vot = os.path.join(C, 'matched_stars.vot')
with open(vot, 'w') as f:
    f.write('<?xml version="1.0"?>\n<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE>\n'
            '<FIELD name="kepid" datatype="long"/><FIELD name="kra" datatype="double" unit="deg"/>'
            '<FIELD name="kdec" datatype="double" unit="deg"/>\n<DATA><TABLEDATA>\n')
    for k in sorted(stars):
        f.write(f'<TR><TD>{k}</TD><TD>{stars[k][0]!r}</TD><TD>{stars[k][1]!r}</TD></TR>\n')
    f.write('</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>\n')
ranges, npix = AF.source_id_ranges(stars, order=10)
rng = '(' + ' OR '.join(f'g.source_id BETWEEN {lo} AND {hi}' for lo, hi in ranges) + ')'
adql = ("SELECT u.kepid, g.source_id, g.ra, g.dec, g.ref_epoch, g.pmra, g.pmdec, g.parallax, g.parallax_error, "
        "g.phot_g_mean_mag FROM tap_upload.up AS u JOIN gaiadr4.gaia_source AS g "
        f"ON 1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.kra, u.kdec, {AF.RADIUS_DEG!r})) WHERE {rng}")
cone = pd.read_csv(AF.gaia_async('cone_matched_stars', adql, upload=vot))

# ---------------- separations, G - Kp, match_quality ----------------
g = cone.merge(star.rename(columns={'ra': 'kra', 'dec': 'kdec'}), left_on='kepid', right_index=True)
dt = g.ref_epoch - KIC_EPOCH
ra0 = g.ra - g.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.radians(g.dec)); dec0 = g.dec - g.pmdec.fillna(0) * dt / 3.6e6
sep = lambda ra, dec: 3600 * np.hypot((ra - g.kra) * np.cos(np.radians(g.kdec)), dec - g.kdec)
g['sep_kic_epoch_arcsec'] = sep(ra0, dec0); g['sep_gaia_epoch_arcsec'] = sep(g.ra, g.dec)
g['dmag_g_minus_kp'] = g.phot_g_mean_mag - g.koi_kepmag
cpart = {}
for k, c in g.groupby('kepid'):
    c = c.sort_values('sep_kic_epoch_arcsec').reset_index(drop=True); b = c.iloc[0]
    ok = (b.sep_kic_epoch_arcsec < 1.0 and abs(b.dmag_g_minus_kp) < 0.5
          and (len(c) == 1 or c.sep_kic_epoch_arcsec[1] > 2 * b.sep_kic_epoch_arcsec + 0.3
               or c.phot_g_mean_mag[1] > b.phot_g_mean_mag + 2))
    cpart[k] = (int(c.source_id.iloc[0]), 'secure' if ok else 'CHECK', len(c))

src_rows = []
for t in TABLES:
    for k, sid in match[t][['kepid', 'source_id']].drop_duplicates().itertuples(index=False):
        src_rows.append((int(k), int(sid), t))
src = pd.DataFrame(src_rows, columns=['kepid', 'source_id', 'table']).groupby(['kepid', 'source_id']).table.agg(
    lambda x: ';'.join(sorted(set(x), key=TABLES.index))).reset_index().rename(columns={'table': 'gaia_tables'})
src = src.merge(g[['kepid', 'source_id', 'sep_kic_epoch_arcsec', 'sep_gaia_epoch_arcsec', 'phot_g_mean_mag', 'dmag_g_minus_kp',
                   'parallax', 'parallax_error']], on=['kepid', 'source_id'], how='left')
assert src.sep_kic_epoch_arcsec.notna().all(), 'a matched Gaia source is missing from the cone query'
src['is_counterpart'] = [cpart[k][0] == s for k, s in zip(src.kepid, src.source_id)]
src['match_quality'] = [cpart[k][1] if c else 'CHECK' for k, c in zip(src.kepid, src.is_counterpart)]
src['n_gaia_within_5arcsec'] = [cpart[k][2] for k in src.kepid]
for c_ in ('sep_kic_epoch_arcsec', 'sep_gaia_epoch_arcsec', 'dmag_g_minus_kp'):
    src[c_] = src[c_].round(3)
src = src.sort_values(['kepid', 'source_id'])
src.to_csv(os.path.join(ROOT, 'tier1_gaia_sources.csv'), index=False)
sq = src.set_index(['kepid', 'source_id'])

# ---------------- period labels ----------------
def gaia_periods(t):
    m = match[t].copy()
    if t == 'eclipsing_binary':
        m['period'] = 1 / m.frequency; m['period_error'] = m.frequency_error / m.frequency ** 2
    return m


def assess(pk, ek, pg, eg, eb):
    """(label, z) for one Kepler period against one Gaia period"""
    ek = 0.0 if not np.isfinite(ek) else ek; eg = 0.0 if not np.isfinite(eg) else eg
    for lab in ('same period', 'half', 'double', 'third', 'triple'):
        tg = TARGET[lab]; den = math.hypot(ek, tg * eg)
        z = abs(pk - tg * pg) / den if den > 0 else np.nan
        if (np.isfinite(z) and z <= 3) or (eb and abs(pk / (tg * pg) - 1) < 0.01):
            if lab == 'same period' and 6 * eg / pg > WINDOW_MAX:
                return 'period not constrained', z
            return lab, z
    den = math.hypot(ek, eg)
    return 'different period', (abs(pk - pg) / den if den > 0 else np.nan)


koi['koi_period_error'] = (koi.koi_period_err1.abs() + koi.koi_period_err2.abs()) / 2
out = koi[['kepid', 'kepoi_name', 'kepler_name', 'koi_disposition', 'koi_period', 'koi_period_error']].merge(
    L[['kepoi_name', 'l23_status']], on='kepoi_name', how='left')
out['l23_status_now'] = out.l23_status.str[0]
gp = {t: gaia_periods(t) for t in TABLES}
rows = []
for r in out.itertuples(index=False):
    row = r._asdict(); per_table = {}
    for t in TABLES:
        sols = gp[t][gp[t].kepid == r.kepid]
        if not len(sols):
            continue
        res = []
        for s in sols.itertuples():
            lab, z = assess(r.koi_period, r.koi_period_error, s.period, s.period_error, t == 'eclipsing_binary')
            res.append((LABELS.index(lab), z if np.isfinite(z) else np.inf, lab, s))
        _, z, lab, s = min(res, key=lambda x: (x[0], x[1]))
        q = sq.loc[(r.kepid, s.source_id)]
        per_table[t] = lab
        row.update({f'{t}_n_solutions': len(sols), f'{t}_source_id': str(s.source_id), f'{t}_period_d': s.period,
                    f'{t}_period_error_d': s.period_error, f'{t}_ratio': r.koi_period / s.period,
                    f'{t}_z': z if np.isfinite(z) else np.nan, f'{t}_label': lab,
                    f'{t}_sep_kic_epoch_arcsec': q.sep_kic_epoch_arcsec, f'{t}_dmag_g_minus_kp': q.dmag_g_minus_kp,
                    f'{t}_match_quality': q.match_quality})
        if t == 'orbit':
            row['orbit_solution_type'] = s.solution_type
    best = min(per_table.values(), key=LABELS.index)
    row.update(label=best, label_from=';'.join(t for t in TABLES if per_table.get(t) == best))
    rows.append(row)
out = pd.DataFrame(rows)

for t in TABLES:
    out[f'{t}_n_solutions'] = out[f'{t}_n_solutions'].astype('Int64')
    out[f'{t}_ratio'] = out[f'{t}_ratio'].round(6); out[f'{t}_z'] = out[f'{t}_z'].round(2)
cols = (['kepid', 'kepoi_name', 'kepler_name', 'koi_disposition', 'l23_status', 'l23_status_now', 'koi_period', 'koi_period_error',
         'label', 'label_from', 'orbit_solution_type']
        + [f'{t}_{c}' for t in TABLES for c in ('n_solutions', 'source_id', 'period_d', 'period_error_d', 'ratio', 'z', 'label',
                                                 'sep_kic_epoch_arcsec', 'dmag_g_minus_kp', 'match_quality')])
out = out[cols]
assert out.kepoi_name.is_unique and out.label.notna().all() and set(out.kepid) == set(kepids)
out.to_csv(os.path.join(ROOT, 'tier1.csv'), index=False)

# ---------------- counts ----------------
print(f'Tier 1: {len(out)} KOIs on {out.kepid.nunique()} stars; {len(src)} matched Gaia sources '
      f"({(src.match_quality == 'secure').sum()} secure, {(src.match_quality == 'CHECK').sum()} CHECK, "
      f'{(~src.is_counterpart).sum()} of them neighbours, not the counterpart)')
print('KOIs by overall label and NASA disposition:')
print(pd.crosstab(out.label, out.koi_disposition, margins=True).reindex(LABELS + ['All']).to_string())
print('KOIs by label, per Gaia table:')
print(pd.DataFrame({t: out[f'{t}_label'].value_counts() for t in TABLES}).reindex(LABELS).fillna(0).astype(int).to_string())
print('KOIs by overall label and Lissauer+ 2023 status now (P candidate/planet, F false positive, S/R/M rejected; blank: not in the table):')
print(pd.crosstab(out.label, out.l23_status_now.fillna('-'), margins=True).reindex(LABELS + ['All']).to_string())
