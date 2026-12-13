"""Catalogue status of the 113 stars: Lissauer et al. 2023 (PSJ 5, 2024; arXiv 2311.00238) Table 1 and the NASA Exoplanet Archive
DR25 and DR25 supplemental KOI tables.  One row per star -> koi5833_catalogue_status.csv.
usage: python3 -I koi5833_catalogue_status.py <project_dir>
Nothing is fetched.  Inputs: stars_merged.csv; other_queries/lissauer23/Table_1.txt (from the arXiv source of 2311.00238v2);
other_queries/nea_dr25_koi_113.csv, nea_dr25_sup_koi_113.csv (TAP queries, kepid in the 113).
Lissauer Status is four letters: this work, DR25supp, DR25, DR24 (F false positive or alarm, P planet/candidate, N not in that
catalogue, S rejected for S/N < 7.1, M mass > 13 M_Jup by RV, R radius too large).  Per-KOI values are joined with ';' in KOI order.
NASA's Certified False Positive table is not included: it is not offered through TAP, the API or bulk download (see notes)."""
import sys, warnings, pandas as pd
from astropy.io import ascii
OUT = sys.argv[1]; O = OUT + '/other_queries'
warnings.simplefilter('ignore')
s = pd.read_csv(OUT + '/stars_merged.csv')[['kic']]
L = ascii.read(O + '/lissauer23/Table_1.txt', format='mrt').to_pandas()[['KIC', 'KOI', 'Period', 'TDepth', 'b', 'Rp', 'S/N', 'Status']]
L = L[L.KIC.isin(s.kic)].sort_values(['KIC', 'KOI'])
d25 = pd.read_csv(O + '/nea_dr25_koi_113.csv').sort_values(['kepid', 'kepoi_name']); sup = pd.read_csv(O + '/nea_dr25_sup_koi_113.csv').sort_values(['kepid', 'kepoi_name'])
j = lambda v: ';'.join(map(str, v))
flags = lambda g: j(g.koi_fpflag_nt.astype(str) + g.koi_fpflag_ss.astype(str) + g.koi_fpflag_co.astype(str) + g.koi_fpflag_ec.astype(str))
rows = []
for k in sorted(s.kic):
    l = L[L.KIC == k]; a = d25[d25.kepid == k]; b = sup[sup.kepid == k]
    rows.append(dict(kic=k,
        l23_n_koi=len(l), l23_koi=j(l.KOI.map('{:.2f}'.format)), l23_status=j(l.Status), l23_n_pc_now=int((l.Status.str[0] == 'P').sum()),
        l23_n_fp_now=int((l.Status.str[0] == 'F').sum()), l23_n_rejected_snr_radius_mass=int(l.Status.str[0].isin(['S', 'R', 'M']).sum()),
        l23_n_new_koi=int((l.Status.str[1:] == 'NNN').sum()), l23_n_reclassified_vs_dr25sup=int(((l.Status.str[1] != 'N') & (l.Status.str[0] != l.Status.str[1])).sum()),
        l23_period_d=j(l.Period.round(4)), l23_depth_ppm=j(l.TDepth.round(1)), l23_b=j(l.b.round(3)), l23_rp_rearth=j(l.Rp.round(2)), l23_snr=j(l['S/N'].round(1)),
        dr25_n_koi=len(a), dr25_disposition=j(a.koi_disposition), dr25_score=j(a.koi_score.round(3)), dr25_fpflags_nt_ss_co_ec=flags(a) if len(a) else '',
        dr25_comment=j(a.koi_comment.fillna('')),
        dr25sup_n_koi=len(b), dr25sup_disposition=j(b.koi_disposition), dr25sup_fpflags_nt_ss_co_ec=flags(b) if len(b) else '', dr25sup_comment=j(b.koi_comment.fillna(''))))
t = pd.DataFrame(rows); t.to_csv(OUT + '/koi5833_catalogue_status.csv', index=False)
print(f'{len(t)} stars; in Lissauer+23: {(t.l23_n_koi > 0).sum()} stars, {t.l23_n_koi.sum()} KOIs ({t.l23_n_pc_now.sum()} P, {t.l23_n_fp_now.sum()} F, '
      f'{t.l23_n_rejected_snr_radius_mass.sum()} S/R/M; {t.l23_n_new_koi.sum()} KOIs new in Lissauer+23); KOIs reclassified against DR25supp: {t.l23_n_reclassified_vs_dr25sup.sum()} '
      f'on {(t.l23_n_reclassified_vs_dr25sup > 0).sum()} stars; '
      f'in DR25: {(t.dr25_n_koi > 0).sum()} stars; in DR25 supplemental: {(t.dr25sup_n_koi > 0).sum()} stars')
