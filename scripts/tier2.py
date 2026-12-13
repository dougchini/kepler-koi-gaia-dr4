"""Bulk run, Tier 2: geometry tests for the KOIs that Tier 1 labels 'same period' and that NASA's
cumulative table or Lissauer+ 2023 still calls a candidate or confirmed (Lissauer status starting P).
One row per (KOI, Gaia table that gave 'same period'), and in the orbit table one row per solution of the
source that passes the narrow same-period test (an astrometric and an SB1 solution of one source give two rows;
added 7 December 2026 when the archive filter began to return SB1 rows). Numbers and short labels only.

usage: python3 -I scripts/tier2.py <repo_root>

Inputs: tier1.csv, tier1_gaia_sources.csv (tier1.py); cache/archive_filter/nea_cumulative_koi.csv;
gaia_queries/control_orb_*.csv (edge-on control of the 113-star run); other_queries/viz_mann15_stars.tsv.
Writes tier2.csv and tier2_gaia_rows/<table>.csv (the Gaia rows used, Tier 2 sources only).
Fetched once into cache/tier2/: the full Gaia DR4 rows (nss_two_body_orbit, rvs_two_body_orbit,
vari_eclipsing_binary, nss_masses) for the Tier 2 sources; Berger+ 2020 (VizieR J/AJ/159/280) and DR25
keplerstellar (NASA Exoplanet Archive) for the Tier 2 stars; the whole Kepler Eclipsing Binary Catalog
(Kirk+ 2016, VizieR J/AJ/151/68).

Tests, as in the 113-star run (results.py, orbit_geometry.py), whose functions are copied here unchanged:
  period_window_frac  6 sigma_gaia / P_gaia. period_match = 'narrow' if <= 0.25 (CHANCE_MAX), else 'wide':
                      the 113-star run counted a period match only when the window was narrow.
  edge-on test        orbits with an inclination: 'not edge-on' if |i - 90| > max(3 sigma_i, 2 deg);
                      else 'close to edge-on' if at most 5% (EDGE_CHANCE_MAX) of Kepler-field Gaia orbits of the
                      same significance class are as close to edge-on, else 'consistent with edge-on'.
                      sigma_to_eclipse_A/B: how many sigma i must move toward 90 deg before the discs touch.
                      Eclipsing binaries: 'eclipsing'. No inclination: 'no inclination'.
  timing              orbits: conj_check (Gaia conjunctions A and B carried to the Kepler epoch with the
                      Kepler period, or with the Gaia period where the KOI period has no error; 20000 draws of the elements): offset, sigma, chance = trials x 4 sigma / P;
                      'uninformative' if chance > 0.25, else 'consistent' if |offset| < 2 sigma, else 'inconsistent'.
                      conj_role: companion in front or behind at the nearest conjunction (A in front for
                      RVS orbits and the velocity solution types of nss_two_body_orbit, SPECTRO_TYPES; astrometric orbits only where an RVS orbit of the same
                      source fixes the node, as in orbit_geometry.py).
                      Eclipsing binaries: Gaia primary and secondary eclipse times (reference_time + phase /
                      frequency; BKJD = Gaia time + 364.5) against the Kepler ephemeris carried to them, same
                      2 sigma and 25% rules with two eclipses as the trials.
                      *_corr columns (7 December 2026): the same test with (P, e, omega, T) drawn jointly from Gaia's
                      correlation matrix (field 'correlations', order per the DR4 data model, CORR_ORDER), conditional on
                      P = P_Kepler where the Kepler period is used. omega and T are correlated at 0.93-1.00 in these rows, so
                      independent draws overstate the error. RVS orbits carry no full matrix: their *_corr columns repeat
                      the old ones (conj_errors_from says which).
  depth check         orbits: a main-sequence companion of Gaia's minimum mass (nss_masses m2_lower; RVS orbits
                      without one: the mass-function mass at i = 90 deg) gives depth_front_full_ppm in front
                      (full eclipse) and depth_behind_ppm behind (fully hidden), Mann+ 2015 relation as in
                      orbit_geometry.py. Compared with koi_depth. Labels:
                      front: the Kepler depth is at most 2x depth_front_full_ppm (a graze is shallower);
                      behind: m2_for_depth_behind (as orbit_geometry.py: the main-sequence companion mass whose
                      light, hidden, gives the Kepler depth) lies between Gaia's minimum mass and the star's mass.
                      'fits front' / 'fits behind' / 'fits either' / 'fits neither'; '(behind not testable)' where
                      that mass is outside the Mann+ 2015 range and the comparison cannot be decided.
                      Eclipsing binaries: Kepler depth over the Gaia G-band depth of the matched eclipse.
  keb                 Kepler Eclipsing Binary Catalog: 'listed' with its period and morphology, or 'not listed'.
"""
import csv, math, os, sys, urllib.parse
import numpy as np, pandas as pd

ROOT = os.path.abspath(sys.argv[1])
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
import archive_filter as AF
C = os.path.join(ROOT, 'cache', 'tier2'); os.makedirs(C, exist_ok=True); AF.C = C
Q = os.path.join(ROOT, 'gaia_queries'); O = os.path.join(ROOT, 'other_queries')
REF_BKJD = 2457936.875 - 2454833.0      # Gaia DR4 reference epoch J2017.5 in BKJD (results.py)
GAIA_TIME_TO_BKJD = 2455197.5 - 2454833.0
CHANCE_MAX = 0.25; EDGE_CHANCE_MAX = 0.05; DEPTH_TOL = 2.0
# nss_two_body_orbit solution types with velocities: arg_periastron is the primary's and the node is known, so
# conjunction A (nu + omega = 90 deg) has the companion in front. Photometric-only EclipsingBinary rows and purely
# astrometric rows are not in this set (node from an RVS orbit of the same source, if any).
SPECTRO_TYPES = {'AstroSpectroSB1', 'SB1', 'SB2', 'EclipsingSpectroSB1', 'EclipsingSpectroSB2'}
RSUN_AU = 1 / 215.032

# ---------------- Tier 2 set ----------------
ids = {f'{t}_source_id': str for t in ('orbit', 'velocity_orbit', 'eclipsing_binary')}
t1 = pd.read_csv(os.path.join(ROOT, 'tier1.csv'), dtype=ids)
koi = pd.read_csv(os.path.join(ROOT, 'cache', 'archive_filter', 'nea_cumulative_koi.csv')).set_index('kepoi_name')
sel = t1[(t1.label == 'same period') & (t1.koi_disposition.isin(['CANDIDATE', 'CONFIRMED']) | (t1.l23_status_now == 'P'))]
todo = [(r, t) for r in sel.itertuples(index=False) for t in r.label_from.split(';')]
sids = {t: sorted({getattr(r, f'{t}_source_id') for r, tt in todo if tt == t}) for t in ('orbit', 'velocity_orbit', 'eclipsing_binary')}
allsid = sorted(set().union(*sids.values()))
kepids = sorted(set(sel.kepid))
src = pd.read_csv(os.path.join(ROOT, 'tier1_gaia_sources.csv'), dtype={'source_id': str}).set_index(['kepid', 'source_id'])

# ---------------- fetches (each once, cached) ----------------
def by_id(name, table, idl):
    if not idl:
        return pd.DataFrame(columns=['source_id'])
    return pd.read_csv(AF.gaia_async(name, f"SELECT * FROM gaiadr4.{table} WHERE source_id IN ({','.join(idl)})"), dtype={'source_id': str})


orb = by_id('nss_two_body_orbit', 'nss_two_body_orbit', sorted(set(sids['orbit']) | set(sids['velocity_orbit'])))
rvo = by_id('rvs_two_body_orbit', 'rvs_two_body_orbit', sorted(set(sids['orbit']) | set(sids['velocity_orbit'])))
ebt = by_id('vari_eclipsing_binary', 'vari_eclipsing_binary', sids['eclipsing_binary'])
mas = by_id('nss_masses', 'nss_masses', allsid)


def get(url, out):
    p = os.path.join(C, out)
    if not os.path.exists(p):
        st, _, body = AF.fetch(url, timeout=300)
        if st != 200:
            sys.exit(f'FAIL {out} http={st}')
        open(p + '.tmp', 'wb').write(body); os.replace(p + '.tmp', p)
    return p


def vizier_tsv(path):
    rows = [l.rstrip('\n').split('\t') for l in open(path) if l.strip() and not l.startswith('#')]
    return pd.DataFrame([[x.strip() for x in r] for r in rows[3:]], columns=[x.strip() for x in rows[0]])


VZ = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'
klist = ','.join(map(str, kepids))
bg = vizier_tsv(get(VZ + urllib.parse.urlencode({'-source': 'J/AJ/159/280/table2', '-out.max': '1000', 'KIC': klist,
                                                  '-out': 'KIC,Mass,Rad,Avmag'}), 'viz_berger20_tier2.tsv'))
bg = bg.assign(KIC=bg.KIC.astype(int), Mass=pd.to_numeric(bg.Mass), Rad=pd.to_numeric(bg.Rad), Avmag=pd.to_numeric(bg.Avmag)).set_index('KIC')
ks = pd.read_csv(get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode({
    'query': f"select kepid,radius,mass,kepmag,av from keplerstellar where st_delivname='q1_q17_dr25_stellar' and kepid in ({klist})",
    'format': 'csv'}), 'nea_keplerstellar_tier2.csv')).set_index('kepid')
keb = vizier_tsv(get(VZ + urllib.parse.urlencode({'-source': 'J/AJ/151/68/catalog', '-out.max': '10000', '-out': 'KIC,Per,Morph'}),
                     'viz_keb_catalog.tsv'))
keb = keb.assign(KIC=keb.KIC.astype(int), Per=pd.to_numeric(keb.Per), Morph=pd.to_numeric(keb.Morph))
assert len(keb) > 2500, 'Kepler EB catalogue download looks truncated'

# ---------------- copied from orbit_geometry.py: Mann+ 2015 main-sequence companion ----------------
mn = vizier_tsv(os.path.join(O, 'viz_mann15_stars.tsv'))
for c_ in ('Fbol', 'Teff', 'R', 'M', 'gmag', 'rmag'): mn[c_] = pd.to_numeric(mn[c_], errors='coerce')
mn = mn.dropna(subset=['Fbol', 'Teff', 'R', 'M', 'gmag', 'rmag'])
mn['d_pc'] = mn.R*6.957e10 * mn.Teff**2 * np.sqrt(5.670374e-5/(mn.Fbol*1e-8)) / 3.0857e18
mn['kp'] = np.where(mn.gmag - mn.rmag > 0.8, 0.2*mn.gmag + 0.8*mn.rmag, 0.1*mn.gmag + 0.9*mn.rmag)
mn['MKp'] = mn.kp - 5*np.log10(mn.d_pc/10)
C_MKP = np.polyfit(np.log10(mn.M), mn.MKp, 3); C_R = np.polyfit(mn.M, mn.R, 2)
M_LO, M_HI = float(mn.M.min()), float(mn.M.max())
def companion(m2):
    m = float(np.clip(m2, M_LO, M_HI)); return float(np.polyval(C_R, m)), float(np.polyval(C_MKP, np.log10(m))), bool(M_LO <= m2 <= M_HI)

# ---------------- copied from results.py: edge-on control and conjunction timing ----------------
ctl = pd.concat(pd.read_csv(f'{Q}/control_orb_{i}.csv', usecols=['inclination', 'significance']) for i in range(4))
ctl['d'] = (ctl.inclination - 90).abs(); SIG_CLASS = [0, 5, 10, 25, np.inf]
def edge_chances(incl, sig):
    dd = abs(incl - 90); k = int(np.searchsorted(SIG_CLASS, sig, side='right')) - 1
    cls = ctl[(ctl.significance >= SIG_CLASS[k]) & (ctl.significance < SIG_CLASS[k + 1])]
    return float(np.sin(np.radians(dd))), float((cls.d <= dd).mean())

def conj_check(o, t0s, P_fixed=None, n=20000, seed=1):
    if not len(t0s) or not np.isfinite(o.arg_periastron) or not np.isfinite(o.t_periastron): return np.nan, np.nan, np.nan, np.nan, np.nan, 'not possible', None
    r = np.random.default_rng(seed); gs = lambda v, e: r.normal(v, e if np.isfinite(e) else 0.0, n)
    P = gs(o.period, o.period_error) if P_fixed is None else np.full(n, float(P_fixed)); tp = REF_BKJD + gs(o.t_periastron, o.t_periastron_error)
    e = np.clip(gs(o.eccentricity, o.eccentricity_error), 0, 0.97); w = np.radians(gs(o.arg_periastron, o.arg_periastron_error))
    best = None
    for t0 in t0s:
        for lab, nu0 in (('A', np.pi/2), ('B', 3*np.pi/2)):
            nu = nu0 - w; E = 2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2), np.sqrt(1+e)*np.cos(nu/2)); M = E - e*np.sin(E)
            tc = tp + M/(2*np.pi)*P; k = np.round((np.median(tc) - t0)/np.median(P)); off = tc - k*P - t0
            res = (float(np.median(off)), max(float(0.5*(np.percentile(off, 84) - np.percentile(off, 16))), 1e-6), lab)
            if best is None or abs(res[0])/res[1] < abs(best[0])/best[1]: best = res
    off, sig, lab = best; frac = 4*sig/o.period; trials = 2 * (len(t0s) if P_fixed is None else 1); chance = min(1.0, trials*frac)
    return off, sig, frac, trials, chance, 'uninformative' if chance > CHANCE_MAX else 'consistent' if abs(off) < 2*sig else 'inconsistent', lab

# ---------------- conjunction timing with Gaia's correlation matrix (added 7 December 2026) ----------------
# Parameter order of the 'correlations' vector per solution_type, from the Gaia DR4 data model (nss_two_body_orbit, field
# bit_index; read 7 December 2026): the vector is the upper triangle of the correlation matrix, column-major.
CORR_ORDER = {
    'SB1': ['center_of_mass_velocity', 'period', 'semi_amplitude_primary', 'eccentricity', 'arg_periastron', 't_periastron'],
    'SB2': ['center_of_mass_velocity', 'period', 'semi_amplitude_primary', 'semi_amplitude_secondary', 'eccentricity', 'arg_periastron', 't_periastron'],
    'Orbital': ['ra', 'dec', 'parallax', 'pmra', 'pmdec', 'semi_major_axis', 'arg_periastron', 'pos_ascending_node', 'inclination',
                'eccentricity', 'period', 't_periastron'],
    'AstroSpectroSB1': ['ra', 'dec', 'parallax', 'pmra', 'pmdec', 'semi_major_axis', 'arg_periastron', 'pos_ascending_node', 'inclination',
                        'semi_amplitude_primary', 'center_of_mass_velocity', 'eccentricity', 'period', 't_periastron'],
    'OrbitalAlternative': ['ra', 'dec', 'parallax', 'pmra', 'pmdec', 'a_thiele_innes', 'b_thiele_innes', 'f_thiele_innes', 'g_thiele_innes',
                           'eccentricity', 'period', 't_periastron', 'semi_major_axis', 'arg_periastron', 'pos_ascending_node', 'inclination',
                           'astrometric_jitter']}
CORR_ORDER['OrbitalPoorlyConstrained'] = CORR_ORDER['Orbital']
CORR_PARS = ['period', 'eccentricity', 'arg_periastron', 't_periastron']


def corr_block(o):
    """covariance of (P, e, omega, T) from the row's correlations and errors; None where not available"""
    order = CORR_ORDER.get(str(o.get('solution_type', '')))
    c = o.get('correlations', None)
    if order is None or not isinstance(c, str):
        return None
    v = np.array([float(x) for x in c.strip('()[]{}').split(',')])
    n = len(order)
    if len(v) != n*(n - 1)//2:
        return None
    C = np.eye(n); k = 0
    for j in range(1, n):
        for i in range(j):
            C[i, j] = C[j, i] = v[k]; k += 1
    idx = [order.index(p_) for p_ in CORR_PARS]
    S = C[np.ix_(idx, idx)]; sd = np.array([float(o[p_ + '_error']) for p_ in CORR_PARS])
    if not np.all(np.isfinite(S)) or not np.all(np.isfinite(sd)):
        return None
    return S*np.outer(sd, sd)


def conj_check_corr(o, t0s, P_fixed=None, n=20000, seed=1):
    """as conj_check, but (P, e, omega, T) drawn jointly from Gaia's covariance; with the Kepler period fixed, (e, omega, T)
    are drawn from their distribution conditional on P = P_Kepler. Returns conj_check's tuple; None without a matrix."""
    cov = corr_block(o)
    if cov is None or not len(t0s):
        return None
    mu = np.array([float(o[p_]) for p_ in CORR_PARS]); r = np.random.default_rng(seed)
    if P_fixed is None:
        x = r.multivariate_normal(mu, cov, n); P = x[:, 0]; e_, w_, T_ = x[:, 1], x[:, 2], x[:, 3]
    else:
        S11, S12, S22 = cov[1:, 1:], cov[1:, :1], cov[0, 0]
        m = mu[1:] + (S12[:, 0]/S22)*(float(P_fixed) - mu[0]); Sc = S11 - S12 @ S12.T/S22
        x = r.multivariate_normal(m, Sc, n); P = np.full(n, float(P_fixed)); e_, w_, T_ = x[:, 0], x[:, 1], x[:, 2]
    tp = REF_BKJD + T_; e = np.clip(e_, 0, 0.97); w = np.radians(w_)
    best = None
    for t0 in t0s:
        for lab, nu0 in (('A', np.pi/2), ('B', 3*np.pi/2)):
            nu = nu0 - w; E = 2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2), np.sqrt(1+e)*np.cos(nu/2)); M = E - e*np.sin(E)
            tc = tp + M/(2*np.pi)*P; k = np.round((np.median(tc) - t0)/np.median(P)); off = tc - k*P - t0
            off = (off - np.median(off) + P/2) % P - P/2 + np.median(off)     # keep draws on one branch round the median
            res = (float(np.median(off)), max(float(0.5*(np.percentile(off, 84) - np.percentile(off, 16))), 1e-6), lab)
            if best is None or abs(res[0])/res[1] < abs(best[0])/best[1]: best = res
    off, sig, lab = best; frac = 4*sig/o.period; trials = 2 * (len(t0s) if P_fixed is None else 1); chance = min(1.0, trials*frac)
    return off, sig, frac, trials, chance, 'uninformative' if chance > CHANCE_MAX else 'consistent' if abs(off) < 2*sig else 'inconsistent', lab

# ---------------- helpers ----------------
def star_params(k):
    if k in bg.index and np.isfinite(bg.Rad[k]):
        return float(bg.Rad[k]), float(bg.Mass[k]), float(bg.Avmag[k]), 'Berger+ 2020'
    return float(ks.radius[k]), float(ks.mass[k]), float(ks.av[k]), 'DR25 stellar'


def m2_from_mass_function(m1, K, P, e):
    """companion mass [Msun] at i = 90 deg from the RV semi-amplitude K [km/s] of the primary"""
    f = 1.0361e-7 * (1 - e**2)**1.5 * K**3 * P
    lo, hi = 1e-4, 10.0
    for _ in range(100):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if m**3 / (m1 + m)**2 < f else (lo, m)
    return (lo + hi) / 2


def pick(df, sid, period):
    d = df[df.source_id == sid]
    return d.loc[(d.period - period).abs().idxmin()] if len(d) else None


MG = np.linspace(M_LO, M_HI, 2000)
def mass_for(value, curve):
    """copied from orbit_geometry.py: main-sequence mass at which curve (rising with mass) reaches value, as text;
    outside the calibrated range '<lo' or '>hi'"""
    if not np.isfinite(value): return ''
    return f'<{M_LO:.2f}' if value < curve[0] else f'>{M_HI:.2f}' if value > curve[-1] else f'{float(np.interp(value, curve, MG)):.2f}'


def depth_label(dk, front, m_behind, m2min, m1):
    """front: Kepler depth at most DEPTH_TOL x the full-eclipse depth of Gaia's minimum-mass companion.
    behind: the companion mass that gives the Kepler depth when hidden (m_behind) lies between Gaia's minimum
    mass and the star's mass; 'not testable' where m_behind is outside the M-dwarf calibration and the
    comparison cannot be decided."""
    ok_f = bool(np.isfinite(front) and dk <= DEPTH_TOL * front)
    if m_behind.startswith('<'):
        ok_b = False if m2min >= M_LO else None
    elif m_behind.startswith('>'):
        ok_b = False if m1 <= M_HI else None
    else:
        ok_b = m2min <= float(m_behind) <= m1
    lab = ('fits either' if ok_f and ok_b else 'fits front' if ok_f else 'fits behind' if ok_b else 'fits neither')
    return lab + (' (behind not testable)' if ok_b is None else '')


def rnd(x, n):
    return round(float(x), n) if x is not None and np.isfinite(x) else np.nan


def same_period_rows(r, sid):
    """Every nss_two_body_orbit solution of this source that passes Tier 1's narrow same-period test
    (z <= 3 and 6 sigma_gaia / P_gaia <= 0.25), so a source with both an astrometric and a velocity (SB1)
    solution at the Kepler period gets one Tier 2 row for each. Falls back to Tier 1's chosen row."""
    kk = koi.loc[r.kepoi_name]
    ek = np.nanmean([abs(kk.koi_period_err1), abs(kk.koi_period_err2)]); ek = 0.0 if not np.isfinite(ek) else ek
    out_ = []
    for _, o in orb[orb.source_id == sid].iterrows():
        eg = o.period_error if np.isfinite(o.period_error) else 0.0; den = math.hypot(ek, eg)
        if den > 0 and abs(float(kk.koi_period) - o.period) / den <= 3 and 6 * eg / o.period <= CHANCE_MAX:
            out_.append(o)
    chosen = pick(orb, sid, getattr(r, 'orbit_period_d'))
    # Tier 1's chosen solution first, then the others in table order
    return [chosen] + [o for o in out_ if o.name != chosen.name] if out_ else [chosen]


jobs = []
for r, t in todo:
    if t == 'orbit':
        jobs += [(r, t, o) for o in same_period_rows(r, getattr(r, 'orbit_source_id'))]
    else:
        jobs.append((r, t, None))

rows = []
for r, t, o_sel in jobs:
    k = int(r.kepid); kk = koi.loc[r.kepoi_name]; sid = getattr(r, f'{t}_source_id')
    PK, T0, DK = float(kk.koi_period), float(kk.koi_time0bk), float(kk.koi_depth)
    row = dict(kepid=k, kepoi_name=r.kepoi_name, koi_disposition=r.koi_disposition, l23_status=r.l23_status, gaia_table=t,
               source_id=sid, match_quality=src.loc[(k, sid)].match_quality, koi_period=PK, koi_depth_ppm=DK)
    if t == 'eclipsing_binary':
        e = ebt[ebt.source_id == sid].iloc[0]; Pg = 1 / e.frequency; eg = e.frequency_error / e.frequency**2
        row.update(gaia_period_d=Pg, gaia_period_error_d=eg, period_window_frac=6*eg/Pg, edge_on_test='eclipsing')
        res = []
        for lab, ph, phe, dep in (('primary', e.derived_primary_ecl_phase, e.derived_primary_ecl_phase_error, e.derived_primary_ecl_depth),
                                  ('secondary', e.derived_secondary_ecl_phase, e.derived_secondary_ecl_phase_error, e.derived_secondary_ecl_depth)):
            if not np.isfinite(ph): continue
            te = e.reference_time + GAIA_TIME_TO_BKJD + ph / e.frequency; n = round((te - T0) / PK)
            ek = float(np.nanmean([abs(kk.koi_period_err1), abs(kk.koi_period_err2)]))
            e0 = float(np.nanmean([abs(kk.koi_time0bk_err1), abs(kk.koi_time0bk_err2)]))
            sig = math.hypot(math.hypot(e0, n * ek), (phe if np.isfinite(phe) else 0) / e.frequency)
            off = (te - (T0 + n * PK) + PK / 2) % PK - PK / 2
            res.append((abs(off) / max(sig, 1e-6), off, sig, lab, dep))
        if res:
            _, off, sig, lab, dep = min(res); chance = min(1.0, len(res) * 4 * sig / PK)
            gd = 1e6 * (1 - 10**(-0.4 * dep)) if np.isfinite(dep) else np.nan
            row.update(conj_nearest=lab, conj_offset_d=off, conj_offset_sigma_d=sig, conj_chance=chance,
                       timing_test='uninformative' if chance > CHANCE_MAX else 'consistent' if abs(off) < 2*sig else 'inconsistent',
                       gaia_eclipse_depth_ppm=gd, depth_over_gaia=DK / gd if gd > 0 else np.nan,
                       depth_check='similar' if gd > 0 and 0.5 <= DK/gd <= 2 else 'Kepler deeper' if gd > 0 and DK/gd > 2 else 'Kepler shallower' if gd > 0 else 'not possible')
        else:
            row.update(timing_test='not possible', depth_check='not possible')
    else:
        o = o_sel if o_sel is not None else pick(rvo, sid, getattr(r, f'{t}_period_d'))
        perr = o.period_error if np.isfinite(o.period_error) else 0.0
        row.update(gaia_solution_type=o.solution_type if t == 'orbit' else 'RVS orbit', gaia_period_d=o.period, gaia_period_error_d=perr,
                   period_window_frac=6*perr/o.period, gaia_ecc=o.eccentricity, gaia_incl_deg=o.inclination, gaia_incl_error_deg=o.inclination_error)
        # ----- node: which conjunction has the companion in front -----
        rv = rvo[rvo.source_id == sid]
        if t == 'velocity_orbit' or str(o.solution_type) in SPECTRO_TYPES: roleA = 'front'
        elif len(rv) and np.isfinite(rv.arg_periastron.iloc[0]):
            dw = (float(rv.arg_periastron.iloc[0]) - o.arg_periastron + 180) % 360 - 180
            roleA = 'front' if abs(dw) <= 45 else 'behind' if abs(dw) >= 135 else 'not determined'
        else: roleA = 'not determined'
        # ----- timing -----
        pe = [abs(x) for x in (kk.koi_period_err1, kk.koi_period_err2) if np.isfinite(x)]
        measured = bool(pe) and max(pe) > 0      # NASA gives placeholder periods with zero or no error
        off, sig, frac, trials, chance, timing, lab = conj_check(o, [T0], P_fixed=PK if measured else None)
        role = ('not determined' if roleA == 'not determined' else (roleA if lab == 'A' else {'front': 'behind', 'behind': 'front'}[roleA])) if lab else ''
        row.update(conj_nearest=lab, conj_role=role, conj_offset_d=off, conj_offset_sigma_d=sig, conj_chance=chance, timing_test=timing)
        cc = conj_check_corr(o, [T0], P_fixed=PK if measured else None) if t == 'orbit' else None
        if cc is not None:
            off2, sig2, _, _, chance2, timing2, lab2 = cc
            role2 = ('not determined' if roleA == 'not determined' else (roleA if lab2 == 'A' else {'front': 'behind', 'behind': 'front'}[roleA])) if lab2 else ''
            row.update(conj_errors_from='Gaia correlations', conj_nearest_corr=lab2, conj_role_corr=role2, conj_offset_corr_d=off2,
                       conj_offset_sigma_corr_d=sig2, conj_chance_corr=chance2, timing_test_corr=timing2)
        else:
            row.update(conj_errors_from='independent errors (no correlation matrix)' if t == 'velocity_orbit' else 'independent errors (correlations not usable)',
                       conj_nearest_corr=lab, conj_role_corr=role, conj_offset_corr_d=off, conj_offset_sigma_corr_d=sig,
                       conj_chance_corr=chance, timing_test_corr=timing)
        # ----- star, companion, geometry -----
        R1, m1, Av, ssrc = star_params(k)
        mm = mas[mas.source_id == sid]
        m2 = float(mm.m2_lower.iloc[0]) if len(mm) and np.isfinite(mm.m2_lower.iloc[0]) else np.nan; m2src = 'nss_masses m2_lower'
        if not np.isfinite(m2) and 'semi_amplitude_primary' in o and np.isfinite(o.semi_amplitude_primary):
            m2, m2src = m2_from_mass_function(m1, o.semi_amplitude_primary, o.period, o.eccentricity), 'mass function at i=90'
        if not np.isfinite(m2): m2src = 'none'
        plx = o.parallax if 'parallax' in o and np.isfinite(o.parallax) else src.loc[(k, sid)].parallax
        R2, MKp2, inrange = companion(m2) if np.isfinite(m2) else (np.nan, np.nan, False)
        a_au = ((m1 + (m2 if np.isfinite(m2) else 0.0)) * (o.period/365.25)**2)**(1/3); aR = a_au/RSUN_AU/R1
        ee, w = o.eccentricity, np.radians(o.arg_periastron)
        sep = {'A': (1 - ee**2)/(1 + ee*np.sin(w)), 'B': (1 - ee**2)/(1 - ee*np.sin(w))}
        row.update(r1_rsun=R1, m1_msun=m1, star_from=ssrc, m2_msun=m2, m2_from=m2src, m2_in_calibrated_range=inrange, a_over_r1=aR)
        if np.isfinite(o.inclination):
            kr = R2/R1 if np.isfinite(R2) else 0.0
            for x in 'AB':
                crit = np.degrees(np.arcsin(min(1.0, (1 + kr)/(aR*sep[x]))))
                row[f'sigma_to_eclipse_{x}'] = max(0.0, abs(o.inclination - 90) - crit)/o.inclination_error
            edge = abs(o.inclination - 90) <= max(3*o.inclination_error, 2.0)
            sigc = o.significance if t == 'orbit' else np.nan
            p_iso, p_ctl = edge_chances(o.inclination, sigc) if np.isfinite(sigc) else (float(np.sin(np.radians(abs(o.inclination - 90)))), np.nan)
            row.update(edge_on_chance_isotropic=p_iso, edge_on_chance_control=p_ctl,
                       edge_on_test='not edge-on' if not edge else 'close to edge-on' if (np.isfinite(p_ctl) and p_ctl <= EDGE_CHANCE_MAX) else 'consistent with edge-on')
        else:
            row.update(edge_on_test='no inclination')
        # ----- depth -----
        if np.isfinite(m2) and np.isfinite(plx) and plx > 0:
            kr = R2/R1; MKp_tot = float(ks.kepmag[k]) - 5*np.log10(1000/plx/10) - 0.859*Av; fr = min(1.0, 10**(-0.4*(MKp2 - MKp_tot)))
            front, behind = 1e6*kr**2*(1 - fr), 1e6*fr
            mb = mass_for(-(MKp_tot - 2.5*np.log10(DK*1e-6)), -np.polyval(C_MKP, np.log10(MG)))
            row.update(depth_front_full_ppm=front, depth_behind_ppm=behind, depth_over_front=DK/max(front, 1), depth_over_behind=DK/max(behind, 1),
                       m2_for_depth_behind=mb, depth_check=depth_label(DK, front, mb, m2, m1))
        else:
            row.update(depth_check='not possible')
    # ----- Kepler Eclipsing Binary Catalog -----
    kb = keb[keb.KIC == k]
    row.update(keb='listed' if len(kb) else 'not listed', keb_period_d=';'.join(f'{p:.6g}' for p in kb.Per) if len(kb) else '',
               keb_morph=';'.join(f'{m:.2f}' for m in kb.Morph) if len(kb) else '')
    row['period_match'] = 'narrow' if row['period_window_frac'] <= CHANCE_MAX else 'wide'
    rows.append(row)

out = pd.DataFrame(rows)
cols = ['kepid', 'kepoi_name', 'koi_disposition', 'l23_status', 'gaia_table', 'source_id', 'match_quality', 'gaia_solution_type',
        'koi_period', 'gaia_period_d', 'gaia_period_error_d', 'period_window_frac', 'period_match',
        'gaia_ecc', 'gaia_incl_deg', 'gaia_incl_error_deg', 'edge_on_chance_isotropic', 'edge_on_chance_control', 'sigma_to_eclipse_A', 'sigma_to_eclipse_B', 'edge_on_test',
        'conj_nearest', 'conj_role', 'conj_offset_d', 'conj_offset_sigma_d', 'conj_chance', 'timing_test',
        'conj_errors_from', 'conj_nearest_corr', 'conj_role_corr', 'conj_offset_corr_d', 'conj_offset_sigma_corr_d', 'conj_chance_corr', 'timing_test_corr',
        'r1_rsun', 'm1_msun', 'star_from', 'm2_msun', 'm2_from', 'm2_in_calibrated_range', 'a_over_r1',
        'koi_depth_ppm', 'depth_front_full_ppm', 'depth_behind_ppm', 'depth_over_front', 'depth_over_behind', 'm2_for_depth_behind', 'gaia_eclipse_depth_ppm', 'depth_over_gaia', 'depth_check',
        'keb', 'keb_period_d', 'keb_morph']
out = out.reindex(columns=cols)
for c_, n in (('gaia_period_d', 4), ('gaia_period_error_d', 4), ('period_window_frac', 4), ('gaia_ecc', 3), ('gaia_incl_deg', 2), ('gaia_incl_error_deg', 2),
              ('edge_on_chance_isotropic', 3), ('edge_on_chance_control', 3), ('sigma_to_eclipse_A', 1), ('sigma_to_eclipse_B', 1),
              ('conj_offset_d', 2), ('conj_offset_sigma_d', 2), ('conj_chance', 3), ('conj_offset_corr_d', 2), ('conj_offset_sigma_corr_d', 2), ('conj_chance_corr', 3), ('r1_rsun', 2), ('m1_msun', 2), ('m2_msun', 3), ('a_over_r1', 1),
              ('depth_front_full_ppm', 0), ('depth_behind_ppm', 0), ('depth_over_front', 2), ('depth_over_behind', 2), ('gaia_eclipse_depth_ppm', 0), ('depth_over_gaia', 2)):
    out[c_] = pd.to_numeric(out[c_], errors='coerce').round(n)
out.to_csv(os.path.join(ROOT, 'tier2.csv'), index=False)
# the Gaia DR4 rows behind these tests, one small table per Gaia table (only the Tier 2 sources)
gdir = os.path.join(ROOT, 'tier2_gaia_rows'); os.makedirs(gdir, exist_ok=True)
for name, df in (('nss_two_body_orbit', orb), ('rvs_two_body_orbit', rvo), ('vari_eclipsing_binary', ebt), ('nss_masses', mas)):
    df[df.source_id.isin(set(out.source_id))].to_csv(os.path.join(gdir, name + '.csv'), index=False)

# ---------------- print: counts and shortlist ----------------
print(f'Tier 2: {len(out)} rows, {out.kepoi_name.nunique()} KOIs (same period, still candidate or confirmed per NASA or Lissauer+ 2023)')
for c_ in ('period_match', 'edge_on_test', 'timing_test', 'timing_test_corr', 'conj_role', 'depth_check', 'keb'):
    print(f'  {c_}: ' + ', '.join(f'{k} {v}' for k, v in out[c_].fillna('-').value_counts().items()))
ch = out[(out.timing_test != out.timing_test_corr) | (out.conj_nearest.fillna('') != out.conj_nearest_corr.fillna(''))]
print(f'timing label or nearest conjunction changed with the correlation matrix: {len(ch)} rows')
if len(ch):
    print(ch[['kepoi_name', 'gaia_table', 'gaia_solution_type', 'timing_test', 'timing_test_corr', 'conj_nearest', 'conj_nearest_corr',
              'conj_offset_d', 'conj_offset_sigma_d', 'conj_offset_corr_d', 'conj_offset_sigma_corr_d']].to_string(index=False))
