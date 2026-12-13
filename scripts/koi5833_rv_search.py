"""Independent velocities for the 19 Gaia orbit stars: APOGEE DR17 visits and LAMOST DR11 spectra found by position, and for
KIC 10850327 a comparison of the LAMOST velocities with Gaia DR4's radial-velocity orbit (rvs_two_body_orbit).
usage: python3 -I koi5833_rv_search.py <project_dir>   -> koi5833_rv_search.csv, koi5833_rv_vs_gaia.csv
Nothing is fetched.  Inputs: other_queries/viz_rv_orbit19.tsv (scripts/koi5833_rv_query.sh, one VizieR request), orbit_geometry.csv,
gaia_queries/full_{match,rvs_two_body_orbit}.csv.
A row of the VizieR result counts for a star if it lies within 3 arcsec of the star's KIC position.  One row per star and catalogue
(APOGEE DR17; LAMOST DR11 low resolution = dr11sl + dr11ml + dr11al; LAMOST DR11 medium resolution = dr11sm), including stars with none.
Visits: rows with a finite velocity (APOGEE VHelio; LAMOST RV); time span from JD (APOGEE) or MJD (LAMOST).
Comparison: Gaia's orbit V(t) = gamma + K1 [cos(nu + omega) + e cos omega], t_periastron counted from J2017.5 (as results.py).
Fits to the LAMOST velocities: (a) a constant; (b) Gaia's orbit shape and K1 with a free zero-point offset; (c) Gaia's orbit with K1
and offset free.  The prediction's spread comes from 20,000 draws of Gaia's errors (independent normal)."""
import sys, numpy as np, pandas as pd
OUT = sys.argv[1]; KOI = 10850327; JD_REF = 2457936.875; R_MAX = 3.0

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
g = pd.read_csv(OUT + '/orbit_geometry.csv'); m = pd.read_csv(OUT + '/gaia_queries/full_match.csv'); st = m[m.kic.isin(g.kic)].sort_values('kic')
T = viz_tables(OUT + '/other_queries/viz_rv_orbit19.tsv')
def assign(df):
    if not len(df): return df.assign(kic=pd.Series(dtype=int), sep=pd.Series(dtype=float))
    ra, de = num(df.RAJ2000).values, num(df.DEJ2000).values
    d = np.hypot((ra[:, None] - st.kra.values[None, :])*np.cos(np.radians(st.kdec.values))[None, :], de[:, None] - st.kdec.values[None, :])*3600
    i = d.argmin(1); return df.assign(kic=st.kic.values[i], sep=d[np.arange(len(df)), i])[d.min(1) <= R_MAX]
cats = {'APOGEE DR17 (III/286/allvis)': (assign(T.get('III_286_allvis', pd.DataFrame())), 'VHelio', 'e_RV', 'JD', 2400000.0),
        'LAMOST DR11 low resolution (V/162 dr11sl, dr11ml, dr11al)': (assign(pd.concat([T.get(k, pd.DataFrame()) for k in ('V_162_dr11sl', 'V_162_dr11ml', 'V_162_dr11al')], ignore_index=True)), 'RV', 'e_RV', 'MJD', 2400000.5),
        'LAMOST DR11 medium resolution (V/162 dr11sm)': (assign(T.get('V_162_dr11sm', pd.DataFrame())), 'RV', 'e_RV', 'MJD', 2400000.5)}
rows = []
for k in st.kic:
    for cname, (df, vcol, ecol, tcol, toff) in cats.items():
        s = df[df.kic == k] if len(df) else df
        if len(s) and vcol not in s.columns: vcol = next(c for c in ('RV', 'RVlasp1', 'VHelio') if c in s.columns)
        v = num(s[vcol]) if len(s) else pd.Series(dtype=float); s = s[v.notna()] if len(s) else s; v = v.dropna()
        jd = (num(s[tcol]) + (toff - 2400000.0 if tcol == 'MJD' else 0.0)) if len(s) else pd.Series(dtype=float)   # JD - 2400000
        e = num(s[ecol]) if len(s) and ecol in s.columns else pd.Series(dtype=float)
        rows.append(dict(kic=k, catalogue=cname, n_visits=len(s), first_jd=round(jd.min() + 2400000, 2) if len(s) else np.nan, last_jd=round(jd.max() + 2400000, 2) if len(s) else np.nan,
                         span_d=round(jd.max() - jd.min(), 1) if len(s) else np.nan, max_sep_arcsec=round(s.sep.max(), 2) if len(s) else np.nan,
                         rv_mean_kms=round(v.mean(), 2) if len(s) else np.nan, rv_std_kms=round(v.std(ddof=1), 2) if len(s) > 1 else np.nan,
                         rv_err_median_kms=round(e.median(), 2) if len(e.dropna()) else np.nan))
R = pd.DataFrame(rows); R.to_csv(OUT + '/koi5833_rv_search.csv', index=False)

# ---------------- KIC 10850327: LAMOST velocities against Gaia's velocity orbit ----------------
lam = cats['LAMOST DR11 low resolution (V/162 dr11sl, dr11ml, dr11al)'][0]; lam = lam[lam.kic == KOI]
jd = (num(lam.MJD) + 2400000.5).values; v = num(lam.RV).values; ev = num(lam.e_RV).values
o = pd.read_csv(OUT + '/gaia_queries/full_rvs_two_body_orbit.csv'); o = o[o.source_id == int(m[m.kic == KOI].source_id.iloc[0])].iloc[0]
def vel(t, P, tp, e, w, K, g):
    M = 2*np.pi*(t - (JD_REF + tp))/P; E = M.copy()
    for _ in range(50): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    nu = 2*np.arctan2(np.sqrt(1 + e)*np.sin(E/2), np.sqrt(1 - e)*np.cos(E/2)); w = np.radians(w)
    return g + K*(np.cos(nu + w) + e*np.cos(w))
best = vel(jd, o.period, o.t_periastron, o.eccentricity, o.arg_periastron, o.semi_amplitude_primary, o.center_of_mass_velocity)
rng = np.random.default_rng(3); n = 20000; dr = lambda a, b: rng.normal(a, b, n)
P_, tp_, e_, w_, K_, g_ = (dr(o.period, o.period_error), dr(o.t_periastron, o.t_periastron_error), np.clip(dr(o.eccentricity, o.eccentricity_error), 0, 0.95),
                           dr(o.arg_periastron, o.arg_periastron_error), np.abs(dr(o.semi_amplitude_primary, o.semi_amplitude_primary_error)), dr(o.center_of_mass_velocity, o.center_of_mass_velocity_error))
draws = vel(jd[None, :], P_[:, None], tp_[:, None], e_[:, None], w_[:, None], K_[:, None], g_[:, None])
shape = best - o.center_of_mass_velocity                                          # orbital part at the LAMOST epochs (K1 as published)
wt = 1/ev**2
c_const = np.sum(wt*v)/np.sum(wt); chi_const = float(np.sum(wt*(v - c_const)**2))
off = np.sum(wt*(v - shape))/np.sum(wt); chi_gaia = float(np.sum(wt*(v - shape - off)**2))
A = np.stack([np.ones_like(jd), shape/o.semi_amplitude_primary], 1); Aw = A*np.sqrt(wt)[:, None]
cf, *_ = np.linalg.lstsq(Aw, v*np.sqrt(wt), rcond=None); cov = np.linalg.inv(Aw.T @ Aw); chi_k = float(np.sum(wt*(v - A @ cf)**2))
cmp = pd.DataFrame(dict(jd=np.round(jd, 3), obs_date=lam['Obs.Date'].values, lamost_rv_kms=v, lamost_rv_err_kms=ev, gaia_predicted_kms=np.round(best, 2),
                        gaia_predicted_lo_kms=np.round(np.percentile(draws, 16, axis=0), 2), gaia_predicted_hi_kms=np.round(np.percentile(draws, 84, axis=0), 2),
                        gaia_orbital_part_kms=np.round(shape, 2), residual_after_offset_kms=np.round(v - shape - off, 2)))
cmp.to_csv(OUT + '/koi5833_rv_vs_gaia.csv', index=False)
print(f'{len(st)} stars; visits found: ' + '; '.join(f'{c.split(" (")[0]}: {(R[R.catalogue == c].n_visits > 0).sum()} stars' for c in cats))
print(f'KIC {KOI}: {len(v)} LAMOST velocities; constant {c_const:.2f} km/s chi2 {chi_const:.2f} (dof {len(v) - 1}); Gaia orbit + offset {off:+.2f} km/s '
      f'(LAMOST minus Gaia gamma {off - o.center_of_mass_velocity:+.2f}) chi2 {chi_gaia:.2f} (dof {len(v) - 1}); K1 free: {cf[1]:.2f} +/- {np.sqrt(cov[1, 1]):.2f} km/s chi2 {chi_k:.2f} (dof {len(v) - 2}); '
      f'Gaia orbit spans {shape.min():+.2f} to {shape.max():+.2f} km/s at these epochs')
