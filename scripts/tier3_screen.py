"""Bulk run, Tier 3 screen (bulk rule 10) for five KOIs: DR25 flags and comments, SIMBAD references, arXiv search, and APOGEE DR17 /
LAMOST DR11 velocities against Gaia's orbit (as scripts/koi5833_catalogue_status.py, koi5833_rv_query.sh, koi5833_rv_search.py).
usage: python3 -I scripts/tier3_screen.py <repo_root>   -> tier3_screen.csv, tier3_simbad_refs.csv, tier3_arxiv.csv, tier3_rv.csv
Fetched once into cache/tier3/screen/ (rerun offline from there):
  NASA Exoplanet Archive TAP: q1_q17_dr25_koi and q1_q17_dr25_sup_koi rows of the five stars (one request each).
  SIMBAD (Harvard mirror) TAP: basic data and every reference of 'KIC <n>' (one request each, all stars).
  arXiv API: one search per KOI for all:"KIC <n>" OR all:"KOI-<k>" OR all:"KOI <k>" (OR the Kepler name), 3 s apart.
  VizieR (Harvard mirror): APOGEE DR17 visits (III/286/allvis) and LAMOST DR11 (V/162 dr11sl, dr11ml, dr11al, dr11sm), one request
    with +-5 arcsec boxes round the five KIC positions; rows kept within 3 arcsec.
Lissauer+ 2023 status is from Table 1 (other_queries/lissauer23); NASA's Certified False Positive table is not machine-readable
(see notes/koi5833-closeout.md, Item 2b) and is left for a look by hand.
Velocities against Gaia: Gaia's velocity curve V(t) = gamma + K1 [cos(nu + w) + e cos w] (t_periastron from J2017.5).  Where Gaia
has a velocity orbit (rvs_two_body_orbit or an SB1 row) its elements and K1 are used; for an astrometric orbit only, K1 is predicted
from M1, Gaia's minimum M2, P, e and i, and its sign is unknown (omega is uncertain by 180 deg).  With 2 or more epochs: chi2 of a
constant, and of Gaia's shape with K1 free (any sign) plus an offset; K1 free gives the node where it is measured.  Where Gaia gives
gamma (RVS orbit, SB1), also chi2 of Gaia's velocity orbit as published.  With 8 or more epochs, an own Keplerian orbit (P, t_peri,
sqrt(e) sin w, sqrt(e) cos w, K1, gamma) fitted to the survey velocities alone, started at Gaia's elements with either sign of K1;
its mass function and the companion's minimum mass (sin i = 1) with M1 from tier2.csv (Berger+ 2020); and the times of its two
conjunctions (companion in front: nu + omega = 90 deg for the primary's omega; behind: 270 deg) carried to the Kepler dip epoch with
Kepler's period, median and half the 16-84% range over 2000 draws from the fit covariance."""
import sys, os, re, time, csv, urllib.parse, numpy as np, pandas as pd
ROOT = os.path.abspath(sys.argv[1]); sys.path.insert(0, os.path.join(ROOT, 'scripts'))
import archive_filter as AF
C = os.path.join(ROOT, 'cache', 'tier3', 'screen'); os.makedirs(C, exist_ok=True)
KOIS = ['K02677.01', 'K04024.01', 'K05850.01', 'K05284.01', 'K01902.01']
JD_REF = 2457936.875; R_MAX = 3.0; G_SI = 6.674e-11; MSUN = 1.989e30
koi = pd.read_csv(os.path.join(ROOT, 'cache', 'archive_filter', 'nea_cumulative_koi.csv')).set_index('kepoi_name')
t2 = pd.read_csv(os.path.join(ROOT, 'tier2.csv'), dtype={'source_id': str})
orb = pd.read_csv(os.path.join(ROOT, 'tier2_gaia_rows', 'nss_two_body_orbit.csv'), dtype={'source_id': str})
rvo = pd.read_csv(os.path.join(ROOT, 'tier2_gaia_rows', 'rvs_two_body_orbit.csv'), dtype={'source_id': str})
mas = pd.read_csv(os.path.join(ROOT, 'tier2_gaia_rows', 'nss_masses.csv'), dtype={'source_id': str})
st = pd.DataFrame([dict(koi=n, kic=int(koi.loc[n].kepid), kra=float(koi.loc[n].ra), kdec=float(koi.loc[n].dec), kepler_name=koi.loc[n].kepler_name) for n in KOIS])
kl = ','.join(str(k) for k in st.kic)

def get(url, name, pause=0.0):
    p = os.path.join(C, name)
    if not os.path.exists(p):
        time.sleep(pause); code, _, body = AF.fetch(url, timeout=120)
        if code != 200: sys.exit(f'FAIL {name} http={code}')
        open(p + '.tmp', 'wb').write(body); os.replace(p + '.tmp', p)
    return p

NEA = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'
cols = 'kepid,kepoi_name,koi_disposition,koi_pdisposition,koi_score,koi_fpflag_nt,koi_fpflag_ss,koi_fpflag_co,koi_fpflag_ec,koi_comment,koi_period,koi_depth'
d25 = pd.read_csv(get(NEA + urllib.parse.urlencode({'query': f'select {cols} from q1_q17_dr25_koi where kepid in ({kl})', 'format': 'csv'}), 'nea_dr25_koi.csv'))
sup = pd.read_csv(get(NEA + urllib.parse.urlencode({'query': f'select {cols.replace(",koi_score", "")} from q1_q17_dr25_sup_koi where kepid in ({kl})', 'format': 'csv'}), 'nea_dr25_sup_koi.csv'))
SIM = 'https://simbad.harvard.edu/simbad/sim-tap/sync?'
idl = ','.join(f"'KIC {k}'" for k in st.kic)
SQ = {'simbad_basic.csv': f"SELECT i.id, b.main_id, b.otype, b.nbref FROM basic b JOIN ident i ON i.oidref=b.oid WHERE i.id IN ({idl})",
      'simbad_refs.csv': f"SELECT i.id, r.bibcode, r.title, r.nbobject FROM ref r JOIN has_ref h ON h.oidbibref=r.oidbib JOIN ident i ON i.oidref=h.oidref WHERE i.id IN ({idl})"}
SIMBAD_OK = True
for name, q in SQ.items():   # SIMBAD's Harvard mirrors time out at times and CDS is blocked here; then the columns say 'not reached'
    for host in ('simbad.harvard.edu', 'simbad.cfa.harvard.edu'):
        try:
            get(f'https://{host}/simbad/sim-tap/sync?' + urllib.parse.urlencode({'request': 'doQuery', 'lang': 'adql', 'format': 'csv', 'query': q}), name); break
        except Exception as ex: print(f'SIMBAD {host} {name}: {ex}')
    SIMBAD_OK &= os.path.exists(os.path.join(C, name))
simb = pd.read_csv(os.path.join(C, 'simbad_basic.csv')) if SIMBAD_OK else pd.DataFrame(columns=['id', 'main_id', 'otype', 'nbref'])
simr = pd.read_csv(os.path.join(C, 'simbad_refs.csv')) if SIMBAD_OK else pd.DataFrame(columns=['id', 'bibcode', 'title', 'nbobject'])
assert set(simr.columns) >= {'id', 'bibcode', 'nbobject'}, 'SIMBAD reply is not a table'
arx = []
for i, s in st.iterrows():
    num_ = s.koi[1:].split('.')[0].lstrip('0'); terms = [f'all:"KIC {s.kic}"', f'all:"KOI-{num_}"', f'all:"KOI {num_}"'] + ([f'all:"{s.kepler_name.rsplit(" ", 1)[0]}"'] if isinstance(s.kepler_name, str) else [])
    p = get('https://export.arxiv.org/api/query?' + urllib.parse.urlencode({'search_query': ' OR '.join(terms), 'max_results': '50'}), f'arxiv_{s.kic}.xml', pause=3.0)
    x = open(p).read(); tot = re.findall(r'<opensearch:totalResults[^>]*>(\d+)', x)
    for e in re.findall(r'<entry>(.*?)</entry>', x, flags=re.S):
        arx.append(dict(koi=s.koi, kic=s.kic, arxiv_id=re.search(r'<id>http://arxiv.org/abs/([^<]+)</id>', e).group(1),
                        published=re.search(r'<published>([^<]+)', e).group(1)[:10], title=' '.join(re.search(r'<title>(.*?)</title>', e, flags=re.S).group(1).split())))
    st.loc[i, 'arxiv_total'] = int(tot[0]) if tot else -1
arx = pd.DataFrame(arx, columns=['koi', 'kic', 'arxiv_id', 'published', 'title'])
h = 5/3600
ra = ','.join(f'{r - h/np.cos(np.radians(d)):.5f}..{r + h/np.cos(np.radians(d)):.5f}' for r, d in zip(st.kra, st.kdec)); de = ','.join(f'{d - h:.5f}..{d + h:.5f}' for d in st.kdec)
vz = get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=III/286/allvis,V/162/dr11sl,V/162/dr11ml,V/162/dr11al,V/162/dr11sm'
         f'&RAJ2000={ra}&DEJ2000={de}&-out.all&-out.max=5000', 'viz_rv_tier3.tsv')

def viz_tables(path):
    out, cur, hdr, skip = {}, None, None, 0
    for l in open(path):
        l = l.rstrip('\n')
        if l.startswith('#Table'): cur, hdr = l.split('\t')[1].rstrip(':'), None; out[cur] = []; continue
        if l.startswith('#') or cur is None or not l.strip(): continue
        if hdr is None: hdr = [c.strip() for c in l.split('\t')]; skip = 2; continue
        if skip: skip -= 1; continue
        out[cur].append(dict(zip(hdr, [x.strip() for x in l.split('\t')])))
    return {k: pd.DataFrame(v) for k, v in out.items()}
num = lambda s: pd.to_numeric(s, errors='coerce')
T = viz_tables(vz)
def assign(df):
    if not len(df): return df.assign(kic=pd.Series(dtype=int), sep=pd.Series(dtype=float))
    r_, d_ = num(df.RAJ2000).values, num(df.DEJ2000).values
    dd = np.hypot((r_[:, None] - st.kra.values[None, :])*np.cos(np.radians(st.kdec.values))[None, :], d_[:, None] - st.kdec.values[None, :])*3600
    j = dd.argmin(1); return df.assign(kic=st.kic.values[j], sep=dd[np.arange(len(df)), j])[dd.min(1) <= R_MAX]
cats = {'APOGEE DR17': (assign(T.get('III_286_allvis', pd.DataFrame())), 'VHelio', 'e_RV', 'JD', 0.0),
        'LAMOST DR11 LRS': (assign(pd.concat([T.get(k, pd.DataFrame()) for k in ('V_162_dr11sl', 'V_162_dr11ml', 'V_162_dr11al')], ignore_index=True)), 'RV', 'e_RV', 'MJD', 2400000.5),
        'LAMOST DR11 MRS': (assign(T.get('V_162_dr11sm', pd.DataFrame())), 'RV', 'e_RV', 'MJD', 2400000.5)}
vis = []
for cname, (df, vcol, ecol, tcol, toff) in cats.items():
    for _, r in df.iterrows():
        v = num(pd.Series([r.get(vcol)])).iloc[0]
        if not np.isfinite(v): continue
        vis.append(dict(kic=r.kic, catalogue=cname, jd=float(num(pd.Series([r[tcol]])).iloc[0]) + toff, rv_kms=v,
                        rv_err_kms=float(num(pd.Series([r.get(ecol)])).iloc[0]), sep_arcsec=round(r.sep, 2)))
vis = pd.DataFrame(vis, columns=['kic', 'catalogue', 'jd', 'rv_kms', 'rv_err_kms', 'sep_arcsec'])

def vel(t, P, tp, e, w, K, g):
    M = 2*np.pi*(t - (JD_REF + tp))/P; E = M.copy()
    for _ in range(60): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    nu = 2*np.arctan2(np.sqrt(1 + e)*np.sin(E/2), np.sqrt(1 - e)*np.cos(E/2)); w = np.radians(w)
    return g + K*(np.cos(nu + w) + e*np.cos(w))

rows = []
for _, s in st.iterrows():
    k = s.kic; r = dict(koi=s.koi, kic=k)
    a = d25[d25.kepoi_name == s.koi]; b = sup[sup.kepoi_name == s.koi]
    fl = lambda x: f'nt{int(x.koi_fpflag_nt)} ss{int(x.koi_fpflag_ss)} co{int(x.koi_fpflag_co)} ec{int(x.koi_fpflag_ec)}'
    r.update(dr25_disposition=a.koi_disposition.iloc[0] if len(a) else 'not in DR25', dr25_score=a.koi_score.iloc[0] if len(a) else np.nan,
             dr25_fpflags=fl(a.iloc[0]) if len(a) else '', dr25_comment=a.koi_comment.iloc[0] if len(a) else '',
             dr25sup_disposition=b.koi_disposition.iloc[0] if len(b) else 'not in DR25sup', dr25sup_fpflags=fl(b.iloc[0]) if len(b) else '',
             dr25sup_comment=b.koi_comment.iloc[0] if len(b) else '', other_kois_on_star=';'.join(sorted(set(a.kepoi_name.tolist() + d25[d25.kepid == k].kepoi_name.tolist()) - {s.koi})))
    sb = simb[simb.id == f'KIC {k}']; sr = simr[simr.id == f'KIC {k}']
    r.update(simbad_main_id=(sb.main_id.iloc[0] if len(sb) else 'not found') if SIMBAD_OK else 'not reached', simbad_otype=sb.otype.iloc[0] if len(sb) else '', simbad_nbref=int(sb.nbref.iloc[0]) if len(sb) else 0,
             simbad_refs_under_100_objects=int((sr.nbobject < 100).sum()), arxiv_total=int(s.arxiv_total))
    # ----- velocities -----
    vv = vis[vis.kic == k]
    for cname in cats: r[f'n_{cname.replace(" ", "_")}'] = int((vv.catalogue == cname).sum())
    tr = t2[(t2.kepoi_name == s.koi) & (t2.gaia_table == 'orbit')].iloc[0]; sid = tr.source_id
    rv_row = rvo[rvo.source_id == sid]; sb1 = orb[(orb.source_id == sid) & (orb.solution_type == 'SB1')]
    ast = orb[orb.source_id == sid].loc[lambda d: (d.period - tr.gaia_period_d).abs().idxmin()]
    if len(sb1) and abs(sb1.period.iloc[0] - tr.koi_period)/tr.koi_period < 0.01:
        o = sb1.iloc[0]; src = 'Gaia SB1'; K1 = float(o.semi_amplitude_primary); gam = float(o.center_of_mass_velocity)
    elif len(rv_row):
        o = rv_row.iloc[0]; src = 'Gaia RVS orbit'; K1 = float(o.semi_amplitude_primary); gam = float(o.center_of_mass_velocity)
    else:
        o = ast; src = 'astrometric orbit, K1 predicted'; m2 = float(tr.m2_msun) if np.isfinite(tr.m2_msun) else np.nan; gam = np.nan
        K1 = ((2*np.pi*G_SI/(o.period*86400))**(1/3) * m2*MSUN*np.sin(np.radians(o.inclination)) / ((tr.m1_msun + m2)*MSUN)**(2/3) / np.sqrt(1 - o.eccentricity**2)/1e3) if np.isfinite(m2) else np.nan
    r.update(gaia_rv_source=src, gaia_K1_kms=round(K1, 2) if np.isfinite(K1) else np.nan,
             gaia_K1_err_kms=round(float(o.semi_amplitude_primary_error), 2) if src != 'astrometric orbit, K1 predicted' else np.nan, gaia_gamma_kms=round(gam, 2) if np.isfinite(gam) else np.nan)
    good = vv[np.isfinite(vv.rv_err_kms) & (vv.rv_err_kms > 0)]
    if len(good):
        jd, v, ev = good.jd.values, good.rv_kms.values, good.rv_err_kms.values; wt = 1/ev**2
        shape = vel(jd, o.period, o.t_periastron, o.eccentricity, o.arg_periastron, 1.0, 0.0) if np.isfinite(K1) else np.zeros_like(jd)
        r.update(rv_epochs=len(good), rv_span_d=round(jd.max() - jd.min(), 1), rv_mean_kms=round(float(np.sum(wt*v)/np.sum(wt)), 2),
                 rv_err_median_kms=round(float(np.median(ev)), 2), gaia_swing_at_epochs_kms=f'{K1*shape.min():+.2f} to {K1*shape.max():+.2f}' if np.isfinite(K1) else '')
        if len(good) >= 2:
            c0 = np.sum(wt*v)/np.sum(wt); r['chi2_constant'] = round(float(np.sum(wt*(v - c0)**2)), 2); r['dof_constant'] = len(v) - 1
            if np.isfinite(K1) and np.isfinite(gam):   # Gaia's velocity orbit as published (K1 and gamma fixed)
                r.update(chi2_gaia_orbit_fixed=round(float(np.sum(wt*(v - gam - K1*shape)**2)), 2), dof_gaia_orbit_fixed=len(v))
            if np.isfinite(K1) and len(good) >= 3 and np.ptp(shape) > 0:
                A = np.stack([np.ones_like(jd), shape], 1); Aw = A*np.sqrt(wt)[:, None]; cf, *_ = np.linalg.lstsq(Aw, v*np.sqrt(wt), rcond=None); cov = np.linalg.inv(Aw.T @ Aw)
                r.update(K1_fit_kms=round(float(cf[1]), 2), K1_fit_err_kms=round(float(np.sqrt(cov[1, 1])), 2), chi2_gaia_shape_K_free=round(float(np.sum(wt*(v - A @ cf)**2)), 2), dof_gaia_shape=len(v) - 2,
                         rms_gaia_shape_kms=round(float(np.sqrt(np.mean((v - A @ cf)**2))), 3))
            if len(good) >= 8 and np.isfinite(K1):   # own Keplerian orbit from the survey velocities, started at Gaia's elements
                from scipy.optimize import least_squares
                def res(q):
                    P_, tp_, se_, ce_, K_, g_ = q; e_ = min(se_**2 + ce_**2, 0.95); w_ = np.degrees(np.arctan2(se_, ce_))
                    return (v - vel(jd, P_, tp_, e_, w_, K_, g_))/ev
                best = None
                for K0 in (abs(K1), -abs(K1)):
                    q0 = [o.period, o.t_periastron, np.sqrt(o.eccentricity)*np.sin(np.radians(o.arg_periastron)), np.sqrt(o.eccentricity)*np.cos(np.radians(o.arg_periastron)), K0, c0]
                    f = least_squares(res, q0, x_scale=[max(o.period*0.01, 0.1), o.period*0.05, 0.1, 0.1, 1.0, 1.0])
                    if best is None or f.cost < best.cost: best = f
                q = best.x.copy(); e_ = min(q[2]**2 + q[3]**2, 0.95); w_ = np.degrees(np.arctan2(q[2], q[3])) % 360
                if q[4] < 0: w_ = (w_ + 180) % 360; q[4] = -q[4]
                J = best.jac; cov = np.linalg.pinv(J.T @ J)*max(2*best.cost/(len(v) - 6), 1.0)
                r.update(own_orbit_P_d=round(float(q[0]), 2), own_orbit_P_err_d=round(float(np.sqrt(cov[0, 0])), 2), own_orbit_t_periastron_j2017_5_d=round(float(q[1]), 2), own_orbit_t_periastron_err_d=round(float(np.sqrt(cov[1, 1])), 2), own_orbit_e=round(e_, 3), own_orbit_w_deg=round(w_, 1),
                         own_orbit_K1_kms=round(float(q[4]), 3), own_orbit_K1_err_kms=round(float(np.sqrt(cov[4, 4])), 3), own_orbit_gamma_kms=round(float(q[5]), 3),
                         own_orbit_rms_kms=round(float(np.sqrt(np.mean((best.fun*ev)**2))), 3), own_orbit_chi2=round(float(2*best.cost), 1))
                fm = q[0]*86400*(q[4]*1e3)**3*(1 - e_**2)**1.5/(2*np.pi*G_SI)/MSUN; m1_ = float(tr.m1_msun); mm_ = np.linspace(0.01, 3, 30000)
                r.update(own_orbit_mass_function_msun=round(float(fm), 5), own_orbit_m2_min_msun=round(float(mm_[np.argmin(np.abs(mm_**3/(m1_ + mm_)**2 - fm))]), 3), m1_used_msun=m1_)
                # conjunction times from this orbit alone, carried to the Kepler dips with Kepler's period (2000 draws from the fit covariance)
                rs = np.random.default_rng(11); dq = rs.multivariate_normal(best.x, cov, 2000); T0jd = float(koi.loc[s.koi].koi_time0bk) + 2454833.0; Pk = float(koi.loc[s.koi].koi_period)
                for lab_, nu_add in (('front', 90.0), ('behind', 270.0)):   # primary's omega: nu + omega = 90 deg, star farthest, companion in front
                    off = []
                    for P_, tp_, se_, ce_, K_, _g in dq:
                        e_d = min(se_**2 + ce_**2, 0.95); w_d = np.degrees(np.arctan2(se_, ce_)) + (180.0 if K_ < 0 else 0.0)
                        nu_ = np.radians(nu_add - w_d); E_ = 2*np.arctan2(np.sqrt(1 - e_d)*np.sin(nu_/2), np.sqrt(1 + e_d)*np.cos(nu_/2)); M_ = E_ - e_d*np.sin(E_)
                        tc_ = JD_REF + tp_ + M_/(2*np.pi)*P_; off.append(((tc_ - T0jd + Pk/2) % Pk) - Pk/2)
                    off = np.array(off); r[f'own_orbit_conj_{lab_}_minus_dip_d'] = round(float(np.median(off)), 2)
                    r[f'own_orbit_conj_{lab_}_minus_dip_sd_d'] = round(float(0.5*(np.percentile(off, 84) - np.percentile(off, 16))), 2)
    rows.append(r)

out = pd.DataFrame(rows); out.to_csv(os.path.join(ROOT, 'tier3_screen.csv'), index=False)
simr.rename(columns={'id': 'simbad_id'}).sort_values(['simbad_id', 'nbobject']).to_csv(os.path.join(ROOT, 'tier3_simbad_refs.csv'), index=False)
arx.to_csv(os.path.join(ROOT, 'tier3_arxiv.csv'), index=False)
vis.sort_values(['kic', 'jd']).to_csv(os.path.join(ROOT, 'tier3_rv.csv'), index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 80)
print(out.T.to_string())
