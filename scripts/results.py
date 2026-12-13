"""Kepler long-period transit candidates against Gaia DR4: detection limits and verdicts, one row per star.
usage: python3 -I results.py <project_dir> [batch_size]
Each call takes the next <batch_size> (default 10) stars of stars_merged.csv that are not yet in results.csv, appends their rows
and prints them as CSV.  Every input is a saved file in <project_dir>/gaia_queries or other_queries (nothing is fetched here), so a
restart simply continues after the last star written.  Run first: resolve_checks.py (position matches marked CHECK), koi_eb.py and orbit_geometry.py (conjunction geometry of the orbit stars).
Gaia rows of a star added after the main run are read from gaia_queries/add_<source_id>_<table>.csv together with full_<table>.csv."""
import sys, os, re, warnings, numpy as np, pandas as pd
warnings.simplefilter('ignore', pd.errors.PerformanceWarning)
OUT = sys.argv[1]; BATCH = int(sys.argv[2]) if len(sys.argv) > 2 else 10
Q = OUT + '/gaia_queries'; RES = OUT + '/results.csv'
MJ = 1047.57                          # Jupiter masses per solar mass
SPAN_D = 5.5 * 365.25                 # Gaia DR4 time span (66 months); beyond this only an acceleration signal is possible
REF_BKJD = 2457936.875 - 2454833.0    # Gaia DR4 reference epoch J2017.5 in Kepler BKJD
GOF_EXCESS = 3.0                      # single-star astrometric_gof_al above this = unmodelled astrometric signal (clean stars here: -2.3..2.4)
RUWE_MILD = 1.4                       # an excess with single-star RUWE below the usual 1.4 threshold is labelled 'mild'
CHANCE_MAX = 0.25                     # a timing or period match that an unrelated event would pass more often than this is uninformative
EDGE_CHANCE_MAX = 0.05                # inclination-based verdicts: at most this share of comparable Kepler-field Gaia orbits is as close to edge-on

# ---------- completeness thresholds, from counts of published DR4 solutions in the Kepler field ----------
# Counts per unit significance against a power law fitted at high significance give, for edge-on orbits, roughly 25% recovered
# at 5 (the publication floor), 50% at 8, 80-90% at 15 and 88-100% at 20; for accelerations 41-64% at 5, 86-98% at 20, ~100% at 25.
S_FLOOR, S_ORB, S_ACC = 5.0, 20.0, 25.0   # publication floor; orbit a0/sigma_a0 and acceleration |g|/sigma_g adopted for ~90% completeness

# ---------- orbit-size uncertainty: sigma_a0 = R(P) * sigma_parallax(single-star fit) ----------
cal = pd.read_csv(Q + '/calib_orbits_edgeon_alle_join.csv')      # published edge-on (70<i<110 deg) 'Orbital' solutions, Kepler field
cal['R_single'] = cal.semi_major_axis_error / cal.plx_err_single
cal['R_orbit'] = cal.semi_major_axis_error / cal.plx_err_orbit
cal['k'] = cal.plx_err_orbit / cal.plx_err_single
EDGES = [0, 300, 410, 650, 900, 1200, 1500, 1650, 1800, 1900, SPAN_D]
cal['pb'] = pd.cut(cal.period, EDGES); clean = cal[cal.ruwe_single < 1.15]   # single-star error not inflated by the orbit itself
rt = pd.DataFrame({'n': cal.groupby('pb', observed=True).size(),
                   'R50': clean.groupby('pb', observed=True).R_single.median(),
                   'R84_clean': clean.groupby('pb', observed=True).R_single.quantile(0.84),
                   'R84_all': cal.groupby('pb', observed=True).R_orbit.quantile(0.84) * clean.groupby('pb', observed=True).k.median()})
rt['R84'] = rt[['R84_clean', 'R84_all']].max(axis=1)      # the larger of the two estimates, to stay conservative
assert len(rt) == len(EDGES) - 1 and rt.notna().all().all() and (rt.n > 0).all(), 'calibration table must have one filled row per period bin'
def R_of(P, col='R84'):
    return float(rt[col].iloc[min(np.searchsorted(EDGES, P, side='left') - 1, len(rt) - 1)])

# ---------- acceleration channel (DR4 model: g/2 (t^2-TA^2) + gdot/6 (t^2-TB^2) t, TA=1.5 yr, TB=2 yr) ----------
SIG_G = 0.89                          # sigma(acceleration component)/sigma(parallax) [yr^-2]; DR4 JerkColour solutions, Kepler field
t = np.linspace(-2.94, 2.55, 400)     # yr from J2017.5 (2014-07-25 .. 2020-01-20)
A = np.c_[np.ones_like(t), t, 0.5*(t**2 - 1.5**2), (t**2 - 2.0**2)*t/6.0]
cov = np.linalg.inv(A.T @ A); SG_REL = np.sqrt(cov[3, 3] / cov[2, 2])
_cache = {}
def acc_response(P, pct):
    """significance of max(acceleration, jerk) per unit a0/sigma_parallax; percentile over the unknown orbital phase"""
    key = (float(P), pct)      # exact period: a rounded key made the value depend on which star was processed first
    if key not in _cache:
        s = []
        for ph in np.linspace(0, 2*np.pi, 73)[:-1]:
            c = np.linalg.lstsq(A, np.sin(2*np.pi*t*365.25/P + ph), rcond=None)[0]
            s.append(max(abs(c[2])/SIG_G, abs(c[3])/(SIG_G*SG_REL)))
        _cache[key] = float(np.percentile(s, pct))
    return _cache[key]

def a0_limit(P, plx, sp, G, vis, conservative=True, use_acc=True):
    """(a0 limit [mas], channel) at period P.  Within the Gaia span either an orbit or an acceleration solution could reveal the
    companion, so the smaller limit applies; beyond the span only an acceleration signal is possible."""
    out = {}
    if P <= SPAN_D and plx/sp > max(7.0, 700.0/P**(2/3)) and G < 16.5 and vis >= 25:
        out['orbit'] = (S_ORB * R_of(P, 'R84') if conservative else S_FLOOR * R_of(P, 'R50')) * sp
    if use_acc and plx/sp > 20 and plx > 0.5 and G < 18:
        out['acceleration'] = (S_ACC / acc_response(P, 10) if conservative else S_FLOOR / acc_response(P, 50)) * sp
    if not out: return np.inf, 'none'
    ch = min(out, key=out.get); return out[ch], ch

def a0_of(m2, m1, P, plx):
    """photocentre semi-major axis [mas]; companion dark below 0.08 Msun, main-sequence flux ratio q^4.5 above"""
    m2 = np.asarray(m2, float); q = m2/m1; l = np.where(m2 < 0.08, 0.0, np.minimum(q, 1.0)**4.5)
    return plx * ((m1 + m2) * (P/365.25)**2)**(1/3) * np.abs(q/(1+q) - l/(1+l))
GRID = np.logspace(-4, 0.5, 3000)
def window(a0lim, m1, P, plx):
    """(lower, upper) edge [Msun] of the companion masses whose photocentre orbit reaches a0lim.  The wobble grows with mass, then
    shrinks again because the companion's own light pulls the photocentre back, and vanishes at equal mass: main-sequence
    companions above the upper edge are NOT excluded.  Companions heavier than the primary are not considered."""
    if not np.isfinite(a0lim): return np.inf, np.nan
    g = GRID[GRID <= max(m1, 0.08)]; ok = g[a0_of(g, m1, P, plx) >= a0lim]
    return (float(ok.min()), float(ok.max())) if len(ok) else (np.inf, np.nan)

def period_union(c):
    """c: this star's rows of candidates_long.csv.  Returns (segments, lower_limits): the merged union of every published bounded
    period range (a period given without a range counts as a point), and the published 'at least' periods, which have no upper end."""
    seg, low = [], []
    for r in c.itertuples():
        if 'lower limit' in r.period_kind: low += [r.period_lo_d] if np.isfinite(r.period_lo_d) else []
        elif np.isfinite(r.period_lo_d) and np.isfinite(r.period_hi_d): seg.append([min(r.period_lo_d, r.period_hi_d), max(r.period_lo_d, r.period_hi_d)])
        elif np.isfinite(r.period_d): seg.append([r.period_d, r.period_d])
    U = []
    for lo, hi in sorted(seg):
        if U and lo <= U[-1][1]: U[-1][1] = max(U[-1][1], hi)
        else: U.append([lo, hi])
    return U, sorted(low)
def period_grid(U):
    g = []
    for lo, hi in U:
        g += list(np.linspace(lo, hi, 2 if hi - lo < 1 else 120)) + [x for e in EDGES[1:] if lo < e < hi for x in (e, e + 1e-6)]
    return np.unique(g)
def limits_over(grid, m1, plx, sp, G, vis, use_acc=True):
    rows = []
    for P in grid:
        a0, ch = a0_limit(P, plx, sp, G, vis, use_acc=use_acc); rows.append((P, a0, ch) + window(a0, m1, P, plx))
    return pd.DataFrame(rows, columns=['P', 'a0', 'ch', 'lo', 'hi'])
def classify(lo, hi):
    """verdict class from the window excluded at every period of the union: lo = heaviest lower edge, hi = lightest upper edge"""
    if not np.isfinite(lo) or not hi > lo: return 'NOT TESTABLE'
    return 'EXCLUDED TO PLANET MASS' if lo*MJ <= 13 else 'EXCLUDED TO BROWN-DWARF MASS' if lo*MJ <= 80 else 'WEAK LIMIT'

def conj_check(o, t0s, P_fixed=None, n=20000, seed=1):
    """Offset (days) between a Kepler event and the nearer conjunction of the Gaia orbit; both conjunctions and every published
    event time are tried and the best is kept; element errors are treated as independent Gaussians.  The conjunction is carried
    back to the Kepler event with the Gaia period, or with the Kepler period (P_fixed) when Kepler measured one that Gaia's agrees with.
    Returns (offset, sigma, window, trials, chance, status).  window = the +-2 sigma interval (4 sigma) as a fraction of the Gaia period.
    trials = the number of independent ways to match: the two conjunctions, times the number of distinct event times when the Gaia
    period carries the conjunction back (with the Kepler period, event times one period apart fall on the same phase and count once).
    An unrelated event passes with chance = trials x window (capped at 1); above CHANCE_MAX the test cannot discriminate and is
    marked uninformative."""
    if not len(t0s) or not np.isfinite(o.arg_periastron) or not np.isfinite(o.t_periastron): return np.nan, np.nan, np.nan, np.nan, np.nan, 'not possible'
    r = np.random.default_rng(seed); gs = lambda v, e: r.normal(v, e if np.isfinite(e) else 0.0, n)
    P = gs(o.period, o.period_error) if P_fixed is None else np.full(n, float(P_fixed)); tp = REF_BKJD + gs(o.t_periastron, o.t_periastron_error)
    e = np.clip(gs(o.eccentricity, o.eccentricity_error), 0, 0.97); w = np.radians(gs(o.arg_periastron, o.arg_periastron_error))
    best = None
    for t0 in t0s:
        for nu0 in (np.pi/2, 3*np.pi/2):
            nu = nu0 - w; E = 2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2), np.sqrt(1+e)*np.cos(nu/2)); M = E - e*np.sin(E)
            tc = tp + M/(2*np.pi)*P; k = np.round((np.median(tc) - t0)/np.median(P)); off = tc - k*P - t0
            res = (float(np.median(off)), max(float(0.5*(np.percentile(off, 84) - np.percentile(off, 16))), 1e-6))
            if best is None or abs(res[0])/res[1] < abs(best[0])/best[1]: best = res
    off, sig = best; frac = 4*sig/o.period; trials = 2 * (len(t0s) if P_fixed is None else 1); chance = min(1.0, trials*frac)
    return off, sig, frac, trials, chance, 'uninformative' if chance > CHANCE_MAX else 'consistent' if abs(off) < 2*sig else 'inconsistent'
def distinct_times(ts, tol=1.0):
    """event times more than tol days apart are distinct events; the same event quoted by two papers counts once (earliest value kept)"""
    out = []
    for x in sorted(ts):
        if not out or x - out[-1] > tol: out.append(float(x))
    return out

# ---------- edge-on control: every Gaia DR4 orbit solution with an inclination in the Kepler field (see control_edgeon.py) ----------
ctl = pd.concat(pd.read_csv(f'{Q}/control_orb_{i}.csv', usecols=['inclination', 'significance']) for i in range(4))
ctl['d'] = (ctl.inclination - 90).abs(); SIG_CLASS = [0, 5, 10, 25, np.inf]
def edge_chances(incl, sig):
    """Chance that an orbit is at least as close to edge-on as observed: (isotropic) sin|i-90| for random orientations, and (control)
    the share of Kepler-field Gaia orbit solutions in the same significance class (below 5, 5-10, 10-25, 25+) that are."""
    dd = abs(incl - 90); k = int(np.searchsorted(SIG_CLASS, sig, side='right')) - 1
    cls = ctl[(ctl.significance >= SIG_CLASS[k]) & (ctl.significance < SIG_CLASS[k + 1])]
    return float(np.sin(np.radians(dd))), float((cls.d <= dd).mean())

def fm(m):
    if not np.isfinite(m): return 'none'
    return f'{m*MJ:.1f} MJup' if m*MJ < 10 else f'{m*MJ:.0f} MJup' if m*MJ < 100 else f'{m:.2f} Msun'
pe = lambda v, e: f'{v:.0f}+/-{e:.0f}' if e >= 10 else f'{v:.1f}+/-{e:.1f}'
mj = lambda m: round(m*MJ, 1) if np.isfinite(m) else np.nan
rnd = lambda x, n: round(float(x), n) if pd.notna(x) else np.nan
def seg_txt(U, low):
    s = '|'.join(f'{(lo + hi)/2:.6g}' if hi - lo < 1 else f'{lo:.0f}-{hi:.0f}' for lo, hi in U)
    return s + (';' if s and low else '') + (f'>={min(low):.0f}' if low else '') if (U or low) else 'none'

# ---------- inputs (left-joined from the star list: one row per input star, whatever Gaia returned) ----------
def rd(name):
    """full_<name>.csv plus the rows of stars added after the main run (add_<source_id>_<name>.csv)"""
    parts = [pd.read_csv(f'{Q}/{f}', dtype={'source_id': str}) for f in ['full_' + name + '.csv'] + sorted(f for f in os.listdir(Q) if re.fullmatch(rf'add_\d+_{name}\.csv', f))]
    return pd.concat([parts[0]] + [x for x in parts[1:] if len(x)], ignore_index=True)
stars = pd.read_csv(OUT + '/stars_merged.csv').sort_values('kic').reset_index(drop=True); longt = pd.read_csv(OUT + '/candidates_long.csv')
match = rd('match'); assert match.source_id.dropna().is_unique; asa = rd('all_source_astrometry').add_suffix('_single').rename(columns={'source_id_single': 'source_id'})
flg = rd('all_source_flags')[['source_id', 'non_single_star']]; apx = rd('ap_xp')
orb, mas, rp, acc, exo, rvo, vpt = (rd(x) for x in ('nss_two_body_orbit', 'nss_masses', 'nss_resolved_pair', 'nss_acceleration_astro', 'gaia_exoplanet_candidates', 'rvs_two_body_orbit', 'vari_planetary_transit_row'))
OTHER = {x: set(rd(x).source_id) for x in ('nss_multiple_orbits', 'nss_non_linear_spectro', 'nss_vim_fl', 'nss_two_body_orbit_supp', 'nss_acceleration_astro_supp', 'nss_multiple_orbits_supp')}
chk = pd.read_csv(Q + '/check_resolution.csv')[['kic', 'resolved_quality', 'match_note', 'match_resolution']]      # from resolve_checks.py
koieb = pd.read_csv(OUT + '/other_queries/koi_eb.csv')      # from koi_eb.py: one row per star
d = stars.merge(match, on='kic', how='left').merge(asa, on='source_id', how='left').merge(flg, on='source_id', how='left').merge(apx, on='source_id', how='left')
d = d.merge(chk, on='kic', how='left').merge(koieb, on='kic', how='left')
d = d.copy(); assert len(d) == len(stars) and list(d.kic) == list(stars.kic), 'left join must keep exactly one row per input star'
assert d.koi_entry.notna().all(), 'koi_eb.csv must hold every star: rerun koi_eb.py'
assert d.astrometric_params_single[d.source_id.notna()].notna().all(), 'a matched star has no single-star astrometry row'

# Evidence from outside Gaia and the candidate papers that bears on a Gaia orbit; appended to verdict_basis, never used to pick the verdict.
EXTERNAL = {
    5951458: 'Published radial velocities contradict this Gaia orbit: Dalba et al. 2024 (arXiv:2401.03021) report a 3378 d, e=0.09 orbit (figures as quoted to this project, not re-derived here), '
             'and the NASA Exoplanet Archive lists KIC 5951458 b among its removed planets citing that paper; Gaia period, eccentricity and inclination for this star are therefore unreliable',
    3230491: 'APOGEE DR17 velocities (20 visits over 1363 d, scripts/apogee_rv_check.py and apogee_rv_period.py) confirm a stellar companion with the eccentricity and orientation of the Gaia orbit '
             '(K=7.1 km/s, minimum mass 0.30 Msun) but prefer a longer period, 2400-3050 d against 1834+/-231 d from Gaia; at 2492 d the companion passes behind the star at periastron exactly at the Kepler event '
             '(BKJD 315.3). The event depth, 8108 ppm, is 2.4 times the depth expected when a 0.30 Msun main-sequence companion is hidden'}
_GEO = []
def geo_row(kic):
    """row of orbit_geometry.csv for this star (written by orbit_geometry.py, which must be run first), or None"""
    if not _GEO:
        assert os.path.exists(OUT + '/orbit_geometry.csv'), 'run scripts/orbit_geometry.py first: results.csv takes eight columns from orbit_geometry.csv'
        _GEO.append(pd.read_csv(OUT + '/orbit_geometry.csv').set_index('kic'))
    return _GEO[0].loc[kic] if kic in _GEO[0].index else None

COLS = ['kic', 'role', 'lists', 'display_period_d', 'display_period_from', 'period_union_d', 'cand_radius_rearth',
        'gaia_dr4_source_id', 'match_quality', 'match_resolution', 'match_sep_arcsec', 'g_minus_kp', 'n_gaia_within_5arcsec', 'g_mag', 'parallax_mas', 'parallax_error_mas', 'distance_pc',
        'ruwe_single', 'excess_noise_mas', 'gof_al_single', 'excess_grade', 'visibility_periods', 'rv_error_kms', 'rv_renorm_gof', 'nss_flag', 'gaia_solution', 'searched_for_orbits_in_dr4',
        'mstar_msun', 'mstar_from', 'span_class', 'frac_union_beyond_span',
        'excl_lo_mjup_display', 'excl_hi_msun_display', 'channel_display', 'a0_limit90_mas_display', 'floor_mjup_display',
        'excl_lo_mjup_weakest', 'period_of_weakest_d', 'channel_weakest', 'excl_hi_msun_min', 'excl_lo_mjup_strongest',
        'verdict', 'provisional', 'verdict_basis',
        'gaia_period_d', 'gaia_period_error_d', 'gaia_a0_mas', 'gaia_significance', 'gaia_ecc', 'gaia_incl_deg', 'gaia_incl_error_deg', 'edge_on_chance_isotropic', 'edge_on_chance_control', 'gaia_m2_lower_msun', 'gaia_m2_upper_msun',
        'gaia_period_in_union', 'kepler_period_match', 'conj_offset_d', 'conj_offset_sigma_d', 'conj_window_frac_of_period', 'conj_trials', 'conj_chance', 'timing_test', 'gaia_accel_mas_yr2', 'gaia_accel_significance',
        'koi_entry', 'dr25_tce', 'kepler_eb_catalogue',      # these three from koi_eb.py
        'conj_nearest_event', 'conj_role', 'b_nearest_conj', 'b_other_conj', 'kepler_depth_ppm', 'depth_if_front_ppm', 'depth_if_behind_ppm', 'edge_on_chance_cell']      # orbit stars only, from orbit_geometry.py

def one_star(s):
    k = int(s.kic); c = longt[longt.kic == k]; U, low = period_union(c); notes = []
    fl = [lab for lab, hit in (('KM19 flagged sample', c.note.str.contains('flagged sample', na=False).any()), ('FM16 P(planet)<0.01', c.note.str.contains('per FM16', na=False).any()),
                               ('H19 FAP>=0.98', c.note.str.contains('per Herman19', na=False).any()), ('U16 EB-like', c.note.str.contains('EB-like', na=False).any()),
                               ('W15 likely false positive', ((c.source == 'Wang15') & c.note.str.contains('false positive', case=False, na=False)).any())) if hit]
    lists = s.lists.replace('KawaharaMasuda19', 'KM19').replace('ForemanMackey16', 'FM16').replace('HansenDittmann26', 'HD26').replace('Wang15', 'W15').replace('Uehara16', 'U16').replace('Herman19', 'H19')
    r = dict.fromkeys(COLS, np.nan)
    r.update(kic=k, role='flagged in source paper: ' + '; '.join(fl) if fl else 'candidate', lists=lists, display_period_d=s.adopted_period_d, display_period_from=s.adopted_from,
             period_union_d=seg_txt(U, low), cand_radius_rearth=s.adopted_rp_rearth, provisional=False, gaia_solution='none',
             koi_entry=s.koi_entry, dr25_tce=s.dr25_tce, kepler_eb_catalogue=s.kepler_eb_catalogue)
    Pd = s.adopted_period_d; tot = sum(hi - lo for lo, hi in U)
    if not U: span, frac = ('lower limit only' if low else 'no period'), np.nan
    else:
        frac = sum(max(0.0, hi - max(lo, SPAN_D)) for lo, hi in U)/tot if tot > 0 else float(U[-1][1] > SPAN_D)
        span = 'within' if U[-1][1] <= SPAN_D else 'beyond' if U[0][0] > SPAN_D else 'crosses'
    r.update(span_class=span, frac_union_beyond_span=rnd(frac, 3))
    # ----- no Gaia counterpart: explicit verdict, Gaia columns stay empty -----
    if pd.isna(s.source_id):
        r.update(match_quality='none', verdict='NO GAIA MATCH', verdict_basis='No Gaia DR4 source within 5 arcsec of the KIC position; nothing can be said.'); return r
    sid = s.source_id; plx, sp, G, vis = s.parallax_single, s.parallax_error_single, s.phot_g_mean_mag, s.visibility_periods_used_single
    mm = mas[mas.source_id == sid]
    m1, m1src = ((s.mstar_msun, s.mstar_from) if pd.notna(s.mstar_msun) else (float(mm.m1.iloc[0]), 'Gaia DR4 nss_masses') if len(mm) and pd.notna(mm.m1.iloc[0])
                 else (float(s.mass_flame), 'Gaia DR4 mass_flame') if pd.notna(s.mass_flame) else (1.0, 'assumed'))
    o_all, a_all, rp_all, ex = orb[orb.source_id == sid], acc[acc.source_id == sid], rp[rp.source_id == sid], exo[exo.source_id == sid]
    sol = [f'{x.solution_type} ({x.subtype})' if pd.notna(x.subtype) else x.solution_type for x in o_all.itertuples()] + ['RVS orbit'] * int((rvo.source_id == sid).any()) \
        + [f'acceleration {x.solution_type}' for x in a_all.itertuples()] + [f'resolved pair {x.solution_type} {x.separation/1000:.2f} arcsec' for x in rp_all.itertuples()] \
        + [f'exoplanet candidate ({x.solution_type})' for x in ex.itertuples()] + [x for x, ids in OTHER.items() if sid in ids]
    mq = s.resolved_quality if pd.notna(s.resolved_quality) else s.match_quality      # a CHECK match takes the outcome of resolve_checks.py
    r.update(gaia_dr4_source_id=sid, match_quality=mq, match_resolution=s.match_resolution, match_sep_arcsec=rnd(s.sep_kic_epoch_arcsec, 2), g_minus_kp=rnd(s.dmag_g_minus_kp, 2), n_gaia_within_5arcsec=int(s.n_gaia_within_5arcsec),
             g_mag=rnd(G, 2), parallax_mas=rnd(plx, 3), parallax_error_mas=rnd(sp, 4), distance_pc=round(1000/plx) if plx > 0 else np.nan,
             ruwe_single=rnd(s.ruwe_single, 3), excess_noise_mas=rnd(s.astrometric_excess_noise_single, 3), gof_al_single=rnd(s.astrometric_gof_al_single, 1),
             visibility_periods=int(vis) if pd.notna(vis) else np.nan, rv_error_kms=rnd(s.radial_velocity_error, 2), rv_renorm_gof=rnd(s.rv_renormalised_gof, 2),
             nss_flag=int(s.non_single_star) if pd.notna(s.non_single_star) else np.nan, gaia_solution=' + '.join(sol) if sol else 'none',
             searched_for_orbits_in_dr4=bool(G < 16.5 and plx > 0.1 and vis > 12 and s.astrometric_params_single == 95), mstar_msun=rnd(m1, 2), mstar_from=m1src)
    if pd.notna(s.match_note): notes.append(s.match_note)
    elif s.match_quality != 'secure':
        notes.append(f'Match needs checking: {s.sep_kic_epoch_arcsec:.2f} arcsec from the KIC position, G-Kp={s.dmag_g_minus_kp:+.2f}'
                     + (f', another Gaia source {s.nearest_neighbour_arcsec:.2f} arcsec away (dG={s.nearest_neighbour_dG:+.1f}); Kepler saw both as one star' if pd.notna(s.nearest_neighbour_arcsec) and s.nearest_neighbour_arcsec < 2 else ''))
    for x in rp_all.itertuples():
        notes.append(f'Gaia resolved-pair entry ({x.solution_type}): companion {x.separation/1000:.2f} arcsec ({x.separation_au:.0f} au) away, far outside the candidate orbit')
    ex_note = []      # where each exoplanet-candidate note sits in notes, so that branch 3 can add to the right one
    for x in ex.itertuples():
        tr = vpt[vpt.source_id == sid]; ptxt = f', period {tr.transit_period.iloc[0]:.2f} d' if len(tr) else ''
        ex_note.append(len(notes)); notes.append(f'Gaia exoplanet-candidate entry {x.gaia_candidate_id} ({x.solution_type}{ptxt}; known system {x.known_system})')
    if pd.notna(s.koi_entry):
        notes.append('NASA Exoplanet Archive: ' + ('no KOI entry' if s.koi_entry == 'none' else 'KOI ' + s.koi_entry) + ('' if s.dr25_tce == 'none' else '; DR25 ' + s.dr25_tce)
                     + f'. Kepler Eclipsing Binary Catalog (Kirk et al. 2016): {s.kepler_eb_catalogue}')
    if s.kic in EXTERNAL: notes.append(EXTERNAL[s.kic])
    done = lambda v, why: (r.update(verdict=v, verdict_basis=why + (' ' + '. '.join(notes) + '.' if notes else '')), r)[1]
    have_plx = pd.notna(plx) and pd.notna(sp) and plx > 0
    # ----- limits across the union of published period ranges (written to the row only where the verdict rests on them) -----
    LIM = {}
    if have_plx and pd.notna(Pd):
        a0d, chd = a0_limit(Pd, plx, sp, G, vis); lod, hid = window(a0d, m1, Pd, plx)
        floor = window(a0_limit(Pd, plx, sp, G, vis, conservative=False)[0], m1, Pd, plx)[0]
        LIM.update(excl_lo_mjup_display=mj(lod), excl_hi_msun_display=rnd(hid, 2), channel_display=chd, a0_limit90_mas_display=rnd(a0d, 3) if np.isfinite(a0d) else np.nan, floor_mjup_display=mj(floor))
    L = limits_over(period_grid(U), m1, plx, sp, G, vis) if have_plx and U else None
    if L is not None:
        iw, ib = int(L.lo.values.argmax()), int(L.lo.values.argmin()); wlo, whi = L.lo[iw], (L.hi.min(skipna=False) if np.isfinite(L.lo).all() else np.nan)
        LIM.update(excl_lo_mjup_weakest=mj(wlo), period_of_weakest_d=round(L.P[iw]), channel_weakest=L.ch[iw], excl_hi_msun_min=rnd(whi, 2), excl_lo_mjup_strongest=mj(L.lo[ib]))
    in_union = lambda P, e: any(lo - 2*e <= P <= hi + 2*e for lo, hi in U) or (not U and bool(low) and P + 2*e >= min(low))
    # ----- branch 1: Gaia orbit solution -----
    if len(o_all):
        o = o_all.loc[o_all.assign(has_i=o_all.inclination.notna())[['has_i', 'significance']].sort_values(['has_i', 'significance'], ascending=False).index[0]]
        t0s = distinct_times(c.t0_bkjd.dropna())
        g = geo_row(int(s.kic))      # conjunction geometry and depths, computed from the same orbit row by orbit_geometry.py
        if g is not None:
            assert abs(g.gaia_period_d - o.period) < 0.06, 'orbit_geometry.csv was made from another orbit row'
            nr = g.conj_nearest if isinstance(g.conj_nearest, str) else None; ot = {'A': 'B', 'B': 'A'}.get(nr)
            b3 = lambda x: f"{g['b_' + x + '_i_minus_1sigma']:g} / {g['b_' + x]:g} / {g['b_' + x + '_i_plus_1sigma']:g}"      # impact parameter at i-1sigma / i / i+1sigma, in stellar radii
            r.update(conj_nearest_event=nr, conj_role=g['role_' + nr] if nr else None, b_nearest_conj=b3(nr) if nr else None, b_other_conj=b3(ot) if nr else None, kepler_depth_ppm=rnd(g.kepler_depth_ppm, 0),
                     depth_if_front_ppm=rnd(g.depth_front_full_ppm, 0), depth_if_behind_ppm=rnd(g.depth_behind_ppm, 0), edge_on_chance_cell=rnd(g.edge_on_chance_cell, 3))
        perr = o.period_error if pd.notna(o.period_error) else 0.0; per_ok = bool(in_union(o.period, perr)) if (U or low) else None
        PK = [(lo + hi)/2 for lo, hi in U if hi - lo < 1 and abs((lo + hi)/2 - o.period) <= 3*perr]      # Kepler-measured period that Gaia's agrees with
        off, sig, win, trials, chance, timing = conj_check(o, t0s, P_fixed=PK[0] if PK else None)
        pmin = min([lo for lo, hi in U] + low) if (U or low) else np.nan
        too_short = bool(o.period + 2*perr < 0.5*pmin)      # would have eclipsed at least twice as often as any published period allows
        per_match = bool(PK) and 6*perr/o.period <= CHANCE_MAX     # Gaia period within 3 sigma of a Kepler-measured period, and that window is narrow
        m2lo, m2hi = (mm.m2_lower.iloc[0], mm.m2_upper.iloc[0]) if len(mm) else (np.nan, np.nan)
        cls = 'COMPANION OF UNKNOWN MASS' if pd.isna(m2lo) else 'STELLAR COMPANION' if m2lo >= 0.08 else 'BROWN-DWARF COMPANION' if m2lo*MJ >= 13 else 'PLANET-MASS COMPANION'
        has_i = pd.notna(o.inclination); nsig = abs(o.inclination - 90)/o.inclination_error if has_i else np.nan
        edge = bool(abs(o.inclination - 90) <= max(3*o.inclination_error, 2.0)) if has_i else None
        p_iso, p_ctl = edge_chances(o.inclination, o.significance) if has_i else (np.nan, np.nan)
        r.update(gaia_period_d=rnd(o.period, 1), gaia_period_error_d=rnd(perr, 1), gaia_a0_mas=rnd(o.semi_major_axis, 3), gaia_significance=rnd(o.significance, 1), gaia_ecc=rnd(o.eccentricity, 2),
                 gaia_incl_deg=rnd(o.inclination, 1), gaia_incl_error_deg=rnd(o.inclination_error, 1), edge_on_chance_isotropic=rnd(p_iso, 3), edge_on_chance_control=rnd(p_ctl, 3), gaia_m2_lower_msun=rnd(m2lo, 3), gaia_m2_upper_msun=rnd(m2hi, 2), gaia_period_in_union=per_ok, kepler_period_match=per_match,
                 conj_offset_d=rnd(off, 0), conj_offset_sigma_d=rnd(sig, 0), conj_window_frac_of_period=rnd(win, 3), conj_trials=rnd(trials, 0), conj_chance=rnd(chance, 3), timing_test=timing)
        why = (f'Gaia orbit P={pe(o.period, perr)} d, e={o.eccentricity:.2f}, significance {o.significance:.0f}' + (f', companion >= {m2lo:.2f} Msun' if pd.notna(m2lo) else '') + '. '
               + (f'Inclination {o.inclination:.1f}+/-{o.inclination_error:.1f} deg: ' + (f'consistent with edge-on ({nsig:.1f} sigma from 90)' if edge else f'not edge-on ({nsig:.0f} sigma from 90), so this companion cannot be the transiting body')
                  + f'. A randomly oriented orbit is this close to edge-on {p_iso*100:.1f}% of the time ({p_ctl*100:.1f}% of Kepler-field Gaia orbits of similar significance are). ' if has_i else 'No inclination (spectroscopic orbit). ')
               + ('' if per_ok is None else f'Gaia period is {"inside" if per_ok else "outside"} the published period ranges ({seg_txt(U, low)} d)' + (', less than half the shortest, so its eclipses would have repeated in the Kepler data' if too_short else '') + '. ')
               + (f'Timing: a Gaia conjunction falls {abs(off):.0f} d {"after" if off > 0 else "before"} the Kepler event{" (carried back with the Kepler period)" if PK else ""}; the +-2 sigma window is {win*100:.1f}% of the period, so with either conjunction{f" and any of {trials//2} event times" if trials > 2 else ""} allowed an unrelated event would pass {chance*100:.1f}% of the time: {timing}' + (' (above 25%, so agreement could easily be chance)' if timing == 'uninformative' else '') + '.' if timing != 'not possible' else 'Timing test not possible.'))
        if edge is False or too_short or (timing == 'inconsistent' and not per_match):
            return done(cls + ', EVENT NOT MATCHED', why + ' The transit candidate itself is not tested: single-star limits do not apply to a star with an orbit solution.')
        outside = ' Note: the Gaia period lies outside every published period range; the match rests on the timing of the event alone.' if per_ok is False else ''
        if per_match:
            return done(cls + ', EVENT MATCHED', why + outside + f' Matched on period: Gaia agrees with the period Kepler measured ({PK[0]:.2f} d) to within 3 sigma, a window of {6*perr/o.period*100:.0f}% of the period.'
                        + (f' The timing offset is {abs(off)/sig:.1f} sigma on formal errors that treat the orbital elements as independent.' if timing == 'inconsistent' else ''))
        if timing == 'consistent': return done(cls + ', EVENT MATCHED', why + outside)
        # timing cannot decide: fall back on inclination, gated on the control share (not on n-sigma consistency with 90 deg)
        if has_i and p_ctl <= EDGE_CHANCE_MAX:
            rest = (f' Verdict rests on inclination: only {p_ctl*100:.1f}% of Kepler-field Gaia orbits of similar significance are this close to edge-on (cut {EDGE_CHANCE_MAX*100:.0f}%), '
                    f'and this star showed a transit-like event.')
            if per_ok is False:
                return done('EDGE-ON COMPANION, PERIOD OUTSIDE PUBLISHED RANGE', why + rest + ' But the Gaia period lies outside every published period range, so the companion is not shown to be the body that caused the event.')
            return done('PROBABLE ECLIPSE BY GAIA COMPANION', why + rest)
        return done(cls + ', TIMING UNINFORMATIVE', why)
    # ----- branch 2: Gaia acceleration solution -----
    if len(a_all):
        a = a_all.sort_values('significance', ascending=False).iloc[0]; g = float(np.hypot(a.acceleration_ra, a.acceleration_dec))
        r.update(gaia_accel_mas_yr2=round(g, 3), gaia_accel_significance=rnd(a.significance, 1))
        why = f'Gaia acceleration solution ({a.solution_type}, significance {a.significance:.0f}, |g|={g:.3f} mas/yr2): a companion with a period comparable to or longer than the 5.5 yr span. '
        if U:
            P1, P2 = max(U[0][0], 0.8*SPAN_D), U[-1][1]; need = [window(g*(P/365.25/(2*np.pi))**2, m1, P, plx)[0] for P in (P1, P2)]
            why += (f'The published period ranges ({seg_txt(U, low)} d) lie well inside the span, where an orbit rather than an acceleration would be expected, so this is probably a different, wider body. ' if U[-1][1] < 0.8*SPAN_D
                    else f'The published period ranges ({seg_txt(U, low)} d) reach the span, so the accelerating body could be the candidate. ')
            if P2 >= P1: why += f'If it is the candidate, with a period of {P1:.0f}-{P2:.0f} d, it needs at least {fm(need[0])} (shortest) to {fm(need[1])} (longest)' + (' ("none": no companion lighter than the star could do it)' if not np.isfinite(need).all() else '') + '. '
        return done('ACCELERATION DETECTED', why + 'Single-star limits are not applied.')
    # ----- branch 3: exoplanet-candidate entry or another Gaia solution table -----
    for i_ex, x in enumerate(ex.itertuples()):
        tr = vpt[vpt.source_id == sid]
        if len(tr) and in_union(tr.transit_period.iloc[0], 0.02*tr.transit_period.iloc[0]): return done('GAIA TRANSIT CANDIDATE AT THE CANDIDATE PERIOD', 'Gaia photometry shows a transit signal at a period inside the published ranges.')
        if not len(tr): return done('GAIA EXOPLANET CANDIDATE (REVIEW)', f'Listed in gaia_exoplanet_candidates ({x.origin}; {x.solution_type}) without an orbit row in the tables queried; needs a manual look.')
        notes[ex_note[i_ex]] += ': a short-period signal, not the long-period candidate'      # falls through to the limits below
    if (rvo.source_id == sid).any() or any(sid in ids for ids in OTHER.values()):
        return done('OTHER GAIA SOLUTION (REVIEW)', 'The star has an entry in ' + ', '.join(['rvs_two_body_orbit'] * int((rvo.source_id == sid).any()) + [x for x, ids in OTHER.items() if sid in ids]) + ' but no astrometric orbit; needs a manual look.')
    # ----- branch 4: no usable parallax, or unmodelled astrometric excess -----
    if not have_plx: return done('NOT TESTABLE', 'Gaia DR4 gives no parallax for this source, so no limit can be computed.')
    if s.astrometric_gof_al_single > GOF_EXCESS:
        nb = (f' A Gaia source {s.nearest_neighbour_arcsec:.2f} arcsec away (dG={s.nearest_neighbour_dG:+.1f}) may be the cause.' if pd.notna(s.nearest_neighbour_arcsec) and s.nearest_neighbour_arcsec < 2 and not len(rp_all) else '')
        mild = bool(s.ruwe_single < RUWE_MILD); r['excess_grade'] = 'mild' if mild else 'strong'
        return done(('MILD ' if mild else '') + 'ASTROMETRIC EXCESS, NO SOLUTION', f'The single-star fit is {"mildly " if mild else ""}poor (RUWE {s.ruwe_single:.2f}, excess noise {s.astrometric_excess_noise_single:.2f} mas, goodness of fit {s.astrometric_gof_al_single:.0f}) '
                    f'but Gaia DR4 publishes no orbit or acceleration solution. A companion signal may be present, so no exclusion limit is given.'
                    + (f' Mild: RUWE is below {RUWE_MILD}, the usual threshold for a suspect fit, so this is weak evidence of a companion.' if mild else '') + nb)
    # ----- branch 5: no Gaia signal: verdict from the limits -----
    r.update(LIM)
    if not U:
        if not low: return done('NOT CONSTRAINED', 'No Gaia signal. No period is published for this event, so no limit can be placed.')
        at_min = f'the ~90% excluded window is {fm(lod)} to {fm(hid)}' if np.isfinite(lod) else 'no dark or main-sequence companion reaches the ~90% level'
        return done('NOT CONSTRAINED', f'No Gaia signal. Only a minimum period is published; at that minimum ({Pd:.0f} d) {at_min}, and the limit weakens without bound for longer periods (beyond 5.5 yr only an acceleration signal is possible).')
    v = classify(wlo, whi)
    if span != 'within': notes.append(f'{frac*100:.0f}% of the period range lies beyond the 5.5 yr span, where only an acceleration signal is possible')
    if v == 'NOT TESTABLE':
        part = '' if not np.isfinite(L.lo[ib]) else f' over part of the period range (best case {fm(L.lo[ib])} at {L.P[ib]:.0f} d)'
        return done(v, f'No Gaia signal, but no dark or main-sequence companion reaches the ~90% level{part}. Publication floor at the display period: {fm(floor) if pd.notna(Pd) else "none"}; only about a quarter of companions at the floor are published.')
    rng = f'{fm(L.lo[ib])} to {fm(wlo)} depending on period' if wlo > 1.05*L.lo[ib] else ''
    why = (f'No Gaia signal. Excluded at ~90% at every period in the range: {fm(wlo)} to {fm(whi)}' + (f' (lower edge {rng})' if ' to ' in rng else '') + f'. Main-sequence companions above {fm(whi)} (mass ratio > {whi/m1:.2f}) are not excluded: '
           f'the photocentre wobble vanishes near equal mass. ' + {'EXCLUDED TO PLANET MASS': 'Brown dwarfs and all but near-twin stars are ruled out.', 'EXCLUDED TO BROWN-DWARF MASS': 'All but near-twin stars are ruled out; a planet or brown dwarf is allowed.',
                                                                    'WEAK LIMIT': 'Only part of the stellar range is ruled out.'}[v])
    if (L.ch == 'acceleration').any():
        La = limits_over(L.P.values, m1, plx, sp, G, vis, use_acc=False)
        alt = classify(La.lo.max(), La.hi.min(skipna=False) if np.isfinite(La.lo).all() else np.nan); r['provisional'] = True
        notes.append(f'PROVISIONAL: rests on the acceleration limit, which is modelled and not calibrated end to end; with the orbit limit alone the verdict would be {alt}')
    if any(abs(wlo*MJ/b - 1) < 0.25 for b in (13, 80)): notes.append('Lower edge is within 25% of a class boundary, so the class is marginal')
    return done(v, why)

if __name__ == '__main__':
    assert not os.path.exists(RES) or list(pd.read_csv(RES, nrows=0).columns) == COLS, 'results.csv was written by another version of this script: move it aside first'
    done_kic = set(pd.read_csv(RES).kic) if os.path.exists(RES) else set()
    todo = d[~d.kic.isin(done_kic)].head(BATCH); n_out = 0
    if len(todo):
        res = pd.DataFrame([one_star(s) for s in todo.itertuples()], columns=COLS)
        for c_ in ('n_gaia_within_5arcsec', 'distance_pc', 'visibility_periods', 'nss_flag', 'period_of_weakest_d', 'conj_offset_d', 'conj_offset_sigma_d', 'conj_trials', 'kepler_depth_ppm', 'depth_if_front_ppm', 'depth_if_behind_ppm'): res[c_] = res[c_].astype('Int64')
        assert len(res) == len(todo) and list(res.kic) == list(todo.kic) and res.verdict.notna().all(), 'batch must return one row with a verdict per input star'
        res.to_csv(RES, mode='a', header=not os.path.exists(RES), index=False)
        print(res.to_csv(index=False), end=''); n_out = len(res)
    allr = pd.read_csv(RES)
    print(f'# batch: {len(todo)} stars in, {n_out} rows out | results.csv now holds {len(allr)} of {len(stars)} stars')
    if len(allr) >= len(stars):
        assert len(allr) == len(stars) and allr.kic.is_unique and set(allr.kic) == set(stars.kic) and allr.verdict.notna().all(), 'output rows must equal input stars'
        print(f'# complete: {len(allr)} output rows = {len(stars)} input stars, each with a verdict')
