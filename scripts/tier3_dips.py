"""Bulk run, Tier 3: Kepler dips of five KOIs, as scripts/koi5833_dips.py did for KOI-5833.01, plus the other conjunction.
usage: python3 -I scripts/tier3_dips.py <repo_root>             -> tier3_dip_fits.csv, tier3_dip_tests.csv, tier3_other_conjunction.csv
       python3 -I scripts/tier3_dips.py <repo_root> KOI [KOI ...]  -> per-KOI parts in cache/tier3/dips_parts/ (to run KOIs in parallel)
       python3 -I scripts/tier3_dips.py <repo_root> --merge        -> the three tables from the five parts
Nothing is fetched.  Inputs: cache/tier3/lightcurves/<kic>/ (scripts/tier3_lc_get.sh), cache/archive_filter/nea_cumulative_koi.csv
(ephemeris), tier2.csv (R1, M1 from Berger+ 2020), tier2_gaia_rows/ (Gaia orbit and masses), other_queries/lissauer23/Table_1.txt
(limb darkening u1, u2), other_queries/viz_mann15_stars.tsv (companion radius against mass, as orbit_geometry.py).
Needs numpy, scipy, astropy, batman-package, emcee.  Random seeds are fixed.

Events: every transit of the KOI ephemeris (NASA cumulative table) with at least 60% of its in-transit cadences and 30% of each side's
baseline.  Groups: each event on its own, except KOI-4024.01 (167 ppm, 157 usable events, a few sigma each), where the events of one quarter
are fitted together with one depth, T14, f and t0 offset ('per-dip' there means per quarter).
Data per event: +-HW around the predicted time, HW = 3 T14 (KOI duration) clipped to 0.5-1.5 d; quality flags as kepler_lc.DROP;
PDCSAP and SAP normalised by the window median.  Each model is multiplied by a quadratic baseline per event window, solved linearly at
every evaluation.  sigma per group = 1.4826 MAD of the residuals of the per-window quadratic outside the core (|dt| > 0.75 T14 + 0.05 d);
beta = red-noise factor from binning those residuals (bins of T14/3, T14/2, T14).
Models (integrated over the 29.4-min cadence, 15 sub-samples), as koi5833_dips.py:
  trapezoid: depth, T14, ingress fraction f = T12/T14 (0 < f <= 0.5), t0 offset.  Per group: least squares (8 starts) then emcee
    (24 walkers, 2000 steps, 700 burned), 16th-84th percentiles.  SAP: least squares only, depth also divided by CROWDSAP.
  front: opaque body in front of the quadratically limb-darkened star (batman), circular orbit with the Kepler period; k = R2/R1, b,
    a/R1 (sets the crossing speed).  'companion': k >= KMIN = radius of Gaia's minimum-mass main-sequence companion / R1 (Mann+ 2015
    relation; where Gaia gives no mass, the lightest calibrated M dwarf).  'small body': any k >= 0.005.
  behind: uniform companion disc hidden by the star (batman secondary eclipse), k >= KMIN, b, a/R1, depth when fully hidden fp
    (fp up to 0.5, about an equal-mass companion; k and fp are not tied to one mass).
  'at Gaia speed': a/R1 fixed so that the crossing speed equals Gaia's sky speed at the conjunction of the event:
    a/R1(Gaia, Kepler's law with M1 + M2) x (1 +- e sin w)/sqrt(1 - e^2) x P_kepler/P_gaia (+ at A, - at B; A: nu + omega = 90 deg).
    The speed at a conjunction does not depend on which node is ascending.
Orbit row used for speed and conjunctions: the Tier 2 row (nss_two_body_orbit), except KOI-4024.01, where Gaia also has an SB1 velocity
orbit at the Kepler period (e 0.13) and the Tier 2 row is an OrbitalAlternative with e 0.72: the SB1 row is used and the other given too.
Joint tests (PDCSAP, per-group t0 offset and baselines): shared depth, T14, f against free depth and T14 (shared f); depth only;
duration only; behind against a front companion (shape only and at Gaia speed); a small body in front against both (at Gaia speed).
Delta chi-square, chi-square p-values, delta BIC, with white sigma and with sigma x beta.
Other conjunction: from the event conjunction X the other one Y follows after D = (t_Y - t_X) mod P, from 20000 draws of Gaia's e and
omega with the Kepler period (as conj_windows.py 'from the event').  Windows: every event time + D (+ n P) inside the Kepler span,
+-2 sigma (at least +-1 d, at most +-P/2, when the timing leaves the other conjunction anywhere in the orbit); the KOI's own
dips (+-(0.6 T14 + 0.1 d) about its ephemeris) are left out of these fits.  Local fits, not a box search: at each trial centre (one cadence apart) a quadratic baseline minus depth x
template over +-max(1 d, 3 x template T14), depth and its error solved linearly (error x beta of the window); templates: the joint
trapezoid of the event with T14 scaled by the speed ratio v_X/v_Y ('event shape'), and a V of the same T14 ('V graze').  Per window:
usable share of trial centres (at least 60% of the template's cadences present), best depth and its significance, and the 3-sigma
limit (3 x median depth error).  b_Y/b_X = separation ratio (1 -+ e sin w)/(1 +- e sin w) is given: only that ratio is fixed by Gaia."""
import sys, os, glob, warnings, numpy as np, pandas as pd
from astropy.io import fits
from scipy.optimize import least_squares
from scipy.stats import chi2 as CHI2
import batman, emcee
ROOT = os.path.abspath(sys.argv[1]); sys.path.insert(0, os.path.join(ROOT, 'scripts'))
import kepler_lc as K
warnings.simplefilter('ignore')
LC = os.path.join(ROOT, 'cache', 'tier3', 'lightcurves'); O = os.path.join(ROOT, 'other_queries')
KOIS = ['K02677.01', 'K04024.01', 'K05850.01', 'K05284.01', 'K01902.01']
ARGS = sys.argv[2:]; PARTS = os.path.join(ROOT, 'cache', 'tier3', 'dips_parts')
MERGE = ARGS == ['--merge']      # combine per-KOI parts (written when KOIs are named on the command line) into the three tables
KOIS = KOIS if (MERGE or not ARGS) else ARGS
GROUP_BY_QUARTER = {'K04024.01'}
SPEED_ROW = {'K04024.01': 'SB1'}         # KOI -> solution_type of the Gaia row used for speed and conjunctions (default: Tier 2 row)
CAD = K.CAD; NS = 15; SUB = ((np.arange(NS) + 0.5)/NS - 0.5)*CAD
REF_BKJD = 2457936.875 - 2454833.0; RSUN_AU = 1/215.032; T_START, T_END = 120.5, 1591.0

koi = pd.read_csv(os.path.join(ROOT, 'cache', 'archive_filter', 'nea_cumulative_koi.csv')).set_index('kepoi_name')
t2 = pd.read_csv(os.path.join(ROOT, 'tier2.csv'), dtype={'source_id': str})
orb = pd.read_csv(os.path.join(ROOT, 'tier2_gaia_rows', 'nss_two_body_orbit.csv'), dtype={'source_id': str})
mas = pd.read_csv(os.path.join(ROOT, 'tier2_gaia_rows', 'nss_masses.csv'), dtype={'source_id': str})
LD = {}
for l in open(os.path.join(O, 'lissauer23', 'Table_1.txt')):
    if len(l) > 551 and l[:8].strip().isdigit():
        LD[f'K{float(l[9:16]):08.2f}'] = [float(l[164:170]), float(l[171:178])]

# ---------- Mann+ 2015 companion radius (as orbit_geometry.py) ----------
def vizier_tsv(path):
    rows = [l.rstrip('\n').split('\t') for l in open(path) if l.strip() and not l.startswith('#')]
    return pd.DataFrame([[x.strip() for x in r] for r in rows[3:]], columns=[x.strip() for x in rows[0]])
mn = vizier_tsv(O + '/viz_mann15_stars.tsv')
for c_ in ('Fbol', 'Teff', 'R', 'M', 'gmag', 'rmag'): mn[c_] = pd.to_numeric(mn[c_], errors='coerce')
mn = mn.dropna(subset=['Fbol', 'Teff', 'R', 'M', 'gmag', 'rmag']); C_R = np.polyfit(mn.M, mn.R, 2); M_LO, M_HI = float(mn.M.min()), float(mn.M.max())
r2_of = lambda m: float(np.polyval(C_R, float(np.clip(m, M_LO, M_HI))))

# ---------- conjunction draws (as results.conj_check / conj_windows.draws) ----------
def conj_draws(o, P_fixed, n=20000, seed=1):
    r = np.random.default_rng(seed); gs = lambda v, e: r.normal(v, e if np.isfinite(e) else 0.0, n)
    P = np.full(n, float(P_fixed)); tp = REF_BKJD + gs(o.t_periastron, o.t_periastron_error)
    e = np.clip(gs(o.eccentricity, o.eccentricity_error), 0, 0.97); w = np.radians(gs(o.arg_periastron, o.arg_periastron_error)); tc = {}
    for lab, nu0 in (('A', np.pi/2), ('B', 3*np.pi/2)):
        nu = nu0 - w; E = 2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2), np.sqrt(1+e)*np.cos(nu/2)); tc[lab] = tp + (E - e*np.sin(E))/(2*np.pi)*P
    return tc, e, w

# ---------- data ----------
def load_star(kic):
    cols = {k: [] for k in ('t', 'pdc', 'sap', 'qual', 'quarter', 'season', 'channel', 'module', 'output', 'crowdsap', 'flfrcsap')}
    for fn in sorted(glob.glob(f'{LC}/{kic}/kplr*_llc.fits')):
        with fits.open(fn) as h:
            d = h[1].data; t = np.asarray(d['TIME'], float)
            ok = ((d['SAP_QUALITY'] & K.DROP) == 0) & np.isfinite(d['PDCSAP_FLUX']) & np.isfinite(d['SAP_FLUX']) & np.isfinite(t)
            n = ok.sum(); cols['t'].append(t[ok]); cols['pdc'].append(np.asarray(d['PDCSAP_FLUX'][ok], float)); cols['sap'].append(np.asarray(d['SAP_FLUX'][ok], float))
            cols['qual'].append(np.asarray(d['SAP_QUALITY'][ok]))
            for k_, src in (('quarter', 0), ('season', 0), ('channel', 0), ('module', 0), ('output', 0)): cols[k_].append(np.full(n, h[0].header[k_.upper()]))
            cols['crowdsap'].append(np.full(n, h[1].header['CROWDSAP'])); cols['flfrcsap'].append(np.full(n, h[1].header['FLFRCSAP']))
    s = {k: np.concatenate(v) for k, v in cols.items()}; o = np.argsort(s['t'])
    return {k: v[o] for k, v in s.items()}

class Group:
    """one or more event windows fitted with one shape; arrays concatenated window by window"""
    def __init__(self, star, events, T14k, HW, label):
        self.label = label; self.events = events; dt, x, y, ys, w = [], [], [], [], []; meta = []
        core = 0.75*T14k + 0.05; self.core = core
        for i, te in enumerate(events):
            m = np.abs(star['t'] - te) < HW
            tt = star['t'][m]; dt.append(tt - te); x.append(tt - te); y.append(star['pdc'][m]/np.median(star['pdc'][m])); ys.append(star['sap'][m]/np.median(star['sap'][m]))
            w.append(np.full(m.sum(), i))
            meta.append(dict(quarter=int(star['quarter'][m][0]), season=int(star['season'][m][0]), channel=int(star['channel'][m][0]), module=int(star['module'][m][0]),
                             output=int(star['output'][m][0]), crowdsap=float(star['crowdsap'][m][0]), flfrcsap=float(star['flfrcsap'][m][0]),
                             rolling_band_cadences=int((((star['qual'][m] & K.ROLLING) != 0) & (np.abs(tt - te) < core)).sum())))
        self.dt = np.concatenate(dt); self.x = np.concatenate(x); self.y = {'PDCSAP': np.concatenate(y), 'SAP': np.concatenate(ys)}; self.w = np.concatenate(w)
        self.start = np.flatnonzero(np.r_[True, np.diff(self.w) != 0]); self.nw = len(events); self.meta = meta
        self.xp = np.stack([self.x**k for k in range(5)])      # powers 0..4 for the normal equations
        self.sig, self.beta = {}, {}
        for lab in ('PDCSAP', 'SAP'):
            oot = np.abs(self.dt) > core; r = np.empty(0)
            for i in range(self.nw):
                mm = oot & (self.w == i); X = np.stack([self.x[mm]**k for k in range(3)], 1); c = np.linalg.lstsq(X, self.y[lab][mm], rcond=None)[0]
                r = np.r_[r, self.y[lab][mm] - X @ c]
            s = 1.4826*np.median(np.abs(r - np.median(r))); betas = []
            for nb in sorted({max(2, int(round(fr*T14k/CAD))) for fr in (1/3, 1/2, 1.0)}):
                mb = len(r)//nb
                if mb < 5: continue
                rb = r[:mb*nb].reshape(mb, nb).mean(1); betas.append(np.std(rb)/(np.std(r)/np.sqrt(nb)*np.sqrt(mb/(mb - 1))))
            self.sig[lab], self.beta[lab] = s, max(1.0, float(np.median(betas))) if betas else 1.0
    def resid(self, shape, lab, scale=1.0):
        """residuals/sigma after the best quadratic baseline per window multiplying shape"""
        y = self.y[lab]; s2 = shape*shape; M = np.empty((self.nw, 3, 3)); b = np.empty((self.nw, 3))
        P = [np.add.reduceat(s2*self.xp[k], self.start) for k in range(5)]
        for i in range(3):
            b[:, i] = np.add.reduceat(shape*self.xp[i]*y, self.start)
            for j in range(3): M[:, i, j] = P[i + j]
        c = np.linalg.solve(M, b[..., None])[..., 0]; base = (c[self.w]*self.xp[:3].T).sum(1)
        return (y - base*shape)/(self.sig[lab]*scale)

def trap(dt, t0, dep, T14, f):
    x = np.abs((dt[:, None] + SUB[None, :]) - t0); T12 = f*T14; h23 = T14/2 - T12
    yy = np.where(x <= h23, dep, np.where(x >= T14/2, 0.0, dep*(T14/2 - x)/max(T12, 1e-9)))
    return 1 - yy.mean(1)

class Batman:
    def __init__(self, dt, P, U):
        self.P = P; self.m = {}; self.p = {}
        for kind in ('pri', 'sec'):
            p = batman.TransitParams(); p.t0 = 0.0; p.per = P; p.rp = 0.1; p.a = 30.0; p.inc = 89.9; p.ecc = 0.0; p.w = 90.0
            p.u = list(U); p.limb_dark = 'quadratic'; p.fp = 1e-3; p.t_secondary = 0.0
            self.p[kind] = p; self.m[kind] = batman.TransitModel(p, dt, supersample_factor=NS, exp_time=CAD, transittype='secondary' if kind == 'sec' else 'primary')
    def front(self, t0, k, b, aR):
        p = self.p['pri']; p.t0, p.rp, p.a, p.inc = t0, k, aR, np.degrees(np.arccos(min(b/aR, 1.0))); return self.m['pri'].light_curve(p)
    def behind(self, t0, k, b, aR, fp):
        p = self.p['sec']; p.t_secondary, p.t0, p.rp, p.a, p.inc, p.fp = t0, t0 - self.P/2, k, aR, np.degrees(np.arccos(min(b/aR, 1.0))), fp
        return self.m['sec'].light_curve(p)/(1 + fp)

def fit(fun, x0, lo, hi, nstart=1, seed=0):
    rng = np.random.default_rng(seed); best = None
    for i in range(nstart):
        x = np.array(x0, float) if i == 0 else lo + (hi - lo)*rng.uniform(size=len(lo))
        x = np.clip(x, lo + 1e-9*(hi - lo), hi - 1e-9*(hi - lo))
        r = least_squares(fun, x, bounds=(lo, hi), x_scale='jac', max_nfev=3000)
        if best is None or r.cost < best.cost: best = r
    return best.x, float(2*best.cost)
def mcmc(fun, x, lo, hi, seed, steps=2000, burn=700, nw=24):
    nw = max(nw, 2*len(x) + 2)   # emcee needs at least twice as many walkers as parameters
    def lnp(p):
        if np.any(p <= lo) or np.any(p >= hi): return -np.inf
        return -0.5*float(np.sum(fun(p)**2))
    rng = np.random.default_rng(seed); p0 = np.clip(x + 1e-4*(hi - lo)*rng.standard_normal((nw, len(x))), lo + 1e-6*(hi - lo), hi - 1e-6*(hi - lo))
    np.random.seed(seed); s = emcee.EnsembleSampler(nw, len(x), lnp); s.run_mcmc(p0, steps, progress=False)   # seed first: emcee copies numpy's state when the sampler is made (7 Dec 2026)
    return s.get_chain(discard=burn, flat=True, thin=5)
q = lambda a: (float(np.percentile(a, 50)), float(np.percentile(a, 50) - np.percentile(a, 16)), float(np.percentile(a, 84) - np.percentile(a, 50)))

if MERGE:
    for key, fn in (('fits', 'tier3_dip_fits.csv'), ('tests', 'tier3_dip_tests.csv'), ('oc', 'tier3_other_conjunction.csv')):
        pd.concat([pd.read_csv(os.path.join(PARTS, f'{key}_{n}.csv')) for n in KOIS], ignore_index=True).to_csv(os.path.join(ROOT, fn), index=False)
    sys.exit(0)
fit_rows, test_rows, oc_rows = [], [], []; seed = 1
for name in KOIS:
    kk = koi.loc[name]; kic = int(kk.kepid); P = float(kk.koi_period); T0 = float(kk.koi_time0bk); T14k = float(kk.koi_duration)/24; D0 = float(kk.koi_depth)*1e-6
    HW = float(np.clip(3*T14k, 0.5, 1.5)); star = load_star(kic)
    evs = []
    for te in T0 + P*np.arange(np.ceil((star['t'][0] - T0)/P), np.floor((star['t'][-1] - T0)/P) + 1):
        dt = star['t'] - te; nin = (np.abs(dt) < T14k/2).sum()
        if nin >= 0.6*T14k/CAD and ((dt > T14k) & (dt < HW)).sum() >= 0.3*(HW - T14k)/CAD and ((dt < -T14k) & (dt > -HW)).sum() >= 0.3*(HW - T14k)/CAD:
            evs.append(float(te))
    if name in GROUP_BY_QUARTER:
        qs = {}
        for te in evs: qs.setdefault(int(star['quarter'][np.argmin(np.abs(star['t'] - te))]), []).append(te)
        groups = [Group(star, v, T14k, HW, f'Q{qq}') for qq, v in sorted(qs.items())]
    else:
        groups = [Group(star, [te], T14k, HW, f'{te:.3f}') for te in evs]
    # ----- per-group trapezoid -----
    tw = min(0.3, max(0.05, 0.5*T14k))
    for g in groups:
        for lab in ('PDCSAP', 'SAP'):
            lo = np.array([-tw, 1e-6, 0.2*T14k, 0.001]); hi = np.array([tw, 0.05, 3*T14k, 0.5])
            fun = lambda p, g=g, lab=lab: g.resid(trap(g.dt, *p), lab)
            x, c2 = fit(fun, [0.0, D0, T14k, 0.2], lo, hi, nstart=8, seed=seed)
            r = dict(koi=name, kic=kic, group=g.label, n_events=g.nw, flux=lab, n=len(g.dt), sigma_ppm=round(1e6*g.sig[lab]), beta=round(g.beta[lab], 2),
                     chi2=round(c2, 1), t0_offset_d=round(x[0], 4),
                     quarter=';'.join(sorted({str(m['quarter']) for m in g.meta})), season=';'.join(sorted({str(m['season']) for m in g.meta})),
                     channel=';'.join(sorted({str(m['channel']) for m in g.meta})), crowdsap=round(float(np.mean([m['crowdsap'] for m in g.meta])), 4),
                     flfrcsap=round(float(np.mean([m['flfrcsap'] for m in g.meta])), 4), rolling_band_cadences=sum(m['rolling_band_cadences'] for m in g.meta))
            if lab == 'SAP':
                r.update(depth_ppm=round(1e6*x[1], 1), t14_h=round(24*x[2], 2), ingress_frac=round(x[3], 3), depth_ppm_over_crowdsap=round(1e6*x[1]/r['crowdsap'], 1))
            else:
                ch = mcmc(fun, x, lo, hi, seed); seed += 1
                for nm, a, sc, nd in (('depth_ppm', ch[:, 1], 1e6, 1), ('t14_h', ch[:, 2], 24, 2), ('ingress_frac', ch[:, 3], 1, 3)):
                    m_, l_, u_ = q(a*sc); r.update({nm: round(m_, nd), nm + '_err_lo': round(l_, nd), nm + '_err_hi': round(u_, nd)})
                r['ingress_frac_95pc_upper'] = round(float(np.percentile(ch[:, 3], 95)), 3)
            fit_rows.append(r)
    # ----- Gaia orbit row, speed, conjunctions -----
    tr = t2[(t2.kepoi_name == name) & (t2.gaia_table == 'orbit')].iloc[0]; sid = tr.source_id
    rows_s = orb[orb.source_id == sid]
    o = rows_s[rows_s.solution_type == SPEED_ROW[name]].iloc[0] if name in SPEED_ROW else rows_s.loc[(rows_s.period - tr.gaia_period_d).abs().idxmin()]
    mm = mas[mas.source_id == sid]
    m2 = float(mm[mm.combination_method.str.startswith('SB1')].m2_lower.iloc[0]) if (o.solution_type == 'SB1' and (mm.combination_method.str.startswith('SB1')).any()) \
        else float(mm.m2_lower.iloc[0]) if len(mm) else np.nan
    R1, M1 = float(tr.r1_rsun), float(tr.m1_msun)
    KMIN = r2_of(m2 if np.isfinite(m2) else M_LO)/R1
    aR_gaia = ((M1 + (m2 if np.isfinite(m2) else 0.0))*(o.period/365.25)**2)**(1/3)/RSUN_AU/R1
    tc, ed, wd = conj_draws(o, P)
    offs = {}
    for lab_c in 'AB':
        off = tc[lab_c] - T0; off = off - np.round(np.median(off)/P)*P
        offs[lab_c] = (float(np.median(off)), float(0.5*(np.percentile(off, 84) - np.percentile(off, 16))))
    X = min(offs, key=lambda c_: abs(offs[c_][0])/offs[c_][1]); Y = 'B' if X == 'A' else 'A'
    e, w = float(o.eccentricity), np.radians(float(o.arg_periastron)); sgn = {'A': 1, 'B': -1}
    speed = lambda c_: (1 + sgn[c_]*e*np.sin(w))/np.sqrt(1 - e**2)
    AR_X = aR_gaia*speed(X)*P/o.period
    sepr = (1 - e**2)/(1 + sgn[Y]*e*np.sin(w)) / ((1 - e**2)/(1 + sgn[X]*e*np.sin(w)))
    other = {}
    if name in SPEED_ROW:      # the Tier 2 row as well, for comparison
        alt = rows_s[rows_s.solution_type != SPEED_ROW[name]]      # since 7 Dec 2026 tier2.csv's first orbit row can be the SB1 row itself
        o2 = alt.loc[(alt.period - P).abs().idxmin()]; tc2, _, _ = conj_draws(o2, P); e2, w2 = float(o2.eccentricity), np.radians(float(o2.arg_periastron))
        oo = {c_: (lambda d: float(np.median(d - np.round(np.median(d)/P)*P)))(tc2[c_] - T0) for c_ in 'AB'}
        other = dict(alt_row=o2.solution_type, alt_ecc=round(e2, 3), alt_A_offset_d=round(oo['A'], 2), alt_B_offset_d=round(oo['B'], 2))
    gaia_info = dict(koi=name, gaia_row=o.solution_type, gaia_period_d=round(float(o.period), 4), gaia_ecc=round(e, 3), gaia_omega_deg=round(float(o.arg_periastron), 1),
                     m1_msun=M1, r1_rsun=R1, m2_min_msun=round(m2, 3) if np.isfinite(m2) else np.nan, kmin=round(KMIN, 4), a_over_r1_gaia=round(aR_gaia, 2),
                     event_conj=X, event_offset_d=round(offs[X][0], 2), event_offset_sigma_d=round(offs[X][1], 2),
                     other_offset_d=round(offs[Y][0], 2), other_offset_sigma_d=round(offs[Y][1], 2),
                     speed_factor_event=round(speed(X), 3), aR_at_gaia_speed=round(AR_X, 2), speed_ratio_event_over_other=round(speed(X)/speed(Y), 3),
                     b_other_over_b_event=round(sepr, 3), **other)
    test_rows.append(dict(test='gaia geometry', sigma='', best_fit='; '.join(f'{k_} {v}' for k_, v in gaia_info.items() if k_ != 'koi'), koi=name))
    # ----- joint fits -----
    lab = 'PDCSAP'; NG = len(groups); BM = [Batman(g.dt, P, LD[name]) for g in groups]
    t0lo, t0hi = [-tw]*NG, [tw]*NG; t00 = [0.0]*NG
    def joint(sh, scale):
        return lambda p: np.concatenate([g.resid(sh(p, i), lab, scale[i]) for i, g in enumerate(groups)])
    specs = {
        'shared depth, T14, f': (lambda p, i: trap(groups[i].dt, p[3 + i], p[0], p[1], p[2]), [D0, T14k, 0.2] + t00, [1e-6, 0.2*T14k, 0.001] + t0lo, [0.05, 3*T14k, 0.5] + t0hi),
        'free depth, shared T14, f': (lambda p, i: trap(groups[i].dt, p[NG + 2 + i], p[i], p[NG], p[NG + 1]), [D0]*NG + [T14k, 0.2] + t00, [1e-6]*NG + [0.2*T14k, 0.001] + t0lo, [0.05]*NG + [3*T14k, 0.5] + t0hi),
        'free T14, shared depth, f': (lambda p, i: trap(groups[i].dt, p[NG + 2 + i], p[0], p[1 + i], p[NG + 1]), [D0] + [T14k]*NG + [0.2] + t00, [1e-6] + [0.2*T14k]*NG + [0.001] + t0lo, [0.05] + [3*T14k]*NG + [0.5] + t0hi),
        'free depth and T14, shared f': (lambda p, i: trap(groups[i].dt, p[2*NG + 1 + i], p[i], p[NG + i], p[2*NG]), [D0]*NG + [T14k]*NG + [0.2] + t00, [1e-6]*NG + [0.2*T14k]*NG + [0.001] + t0lo, [0.05]*NG + [3*T14k]*NG + [0.5] + t0hi),
        'front companion (k >= KMIN), speed free': (lambda p, i: BM[i].front(p[3 + i], p[0], p[1], p[2]), [max(KMIN, 0.05)*1.01, 1.0, 50.0] + t00, [KMIN, 0.0, 2.0] + t0lo, [0.9, 1.9, 3000.0] + t0hi),
        'behind (k >= KMIN), speed free': (lambda p, i: BM[i].behind(p[4 + i], p[0], p[1], p[2], p[3]), [max(KMIN, 0.05)*1.01, 0.5, 50.0, D0] + t00, [KMIN, 0.0, 2.0, 1e-6] + t0lo, [0.9, 1.9, 3000.0, 0.5] + t0hi),
        'small body in front, speed free': (lambda p, i: BM[i].front(p[3 + i], p[0], p[1], p[2]), [max(np.sqrt(D0), 0.006), 0.5, 50.0] + t00, [0.005, 0.0, 2.0] + t0lo, [0.9, 1.9, 3000.0] + t0hi),
        'front companion at Gaia speed': (lambda p, i: BM[i].front(p[2 + i], p[0], p[1], AR_X), [max(KMIN, 0.05)*1.01, 1.0] + t00, [KMIN, 0.0] + t0lo, [0.9, 1.9] + t0hi),
        'behind at Gaia speed': (lambda p, i: BM[i].behind(p[3 + i], p[0], p[1], AR_X, p[2]), [max(KMIN, 0.05)*1.01, 0.5, D0] + t00, [KMIN, 0.0, 1e-6] + t0lo, [0.9, 1.9, 0.5] + t0hi),
        'small body in front at Gaia speed': (lambda p, i: BM[i].front(p[2 + i], p[0], p[1], AR_X), [max(np.sqrt(D0), 0.006), 0.5] + t00, [0.005, 0.0] + t0lo, [0.9, 1.9] + t0hi),
    }
    res = {}
    for sname, scl in (('white', [1.0]*NG), ('beta', [g.beta[lab] for g in groups])):
        for nm, (sf, x0, lo, hi) in specs.items():
            ns = 4 if len(x0) > 20 else 10
            x, c2 = fit(joint(sf, scl), x0, np.array(lo, float), np.array(hi, float), nstart=ns, seed=7)
            res[(sname, nm)] = (c2, len(x0), x)
    ndat = sum(len(g.dt) for g in groups)
    def test(tname, null, alt):
        for sname in ('white', 'beta'):
            c0, k0, _ = res[(sname, null)]; c1, k1, _ = res[(sname, alt)]; dd = k1 - k0; dc = c0 - c1
            test_rows.append(dict(koi=name, test=tname, sigma=sname, null=null, alternative=alt, chi2_null=round(c0, 1), chi2_alt=round(c1, 1), n_data=ndat, extra_par=dd,
                                  delta_chi2=round(dc, 2), p_value=float(f'{CHI2.sf(dc, dd):.3g}') if dd > 0 else np.nan, delta_bic=round(dc - dd*np.log(ndat), 2)))
    test('depth and duration change', 'shared depth, T14, f', 'free depth and T14, shared f')
    test('depth changes', 'shared depth, T14, f', 'free depth, shared T14, f')
    test('duration changes', 'shared depth, T14, f', 'free T14, shared depth, f')
    test('behind against front companion (shape)', 'front companion (k >= KMIN), speed free', 'behind (k >= KMIN), speed free')
    test('behind against front companion, at Gaia speed', 'front companion at Gaia speed', 'behind at Gaia speed')
    test('small body in front against behind, at Gaia speed', 'behind at Gaia speed', 'small body in front at Gaia speed')
    test('behind at Gaia speed against free trapezoid', 'shared depth, T14, f', 'behind at Gaia speed')
    for (sname, nm), (c2, k_, x) in res.items():
        test_rows.append(dict(koi=name, test='fit: ' + nm, sigma=sname, chi2_alt=round(c2, 1), n_data=ndat, extra_par=k_, best_fit=' '.join(f'{v:.5g}' for v in x[:4])))
    sf, x0, lo, hi = specs['shared depth, T14, f']; xs = res[('white', 'shared depth, T14, f')][2]
    ch = mcmc(joint(sf, [1.0]*NG), xs, np.array(lo, float), np.array(hi, float), seed=99, steps=1500, burn=500)
    m_, l_, u_ = q(ch[:, 2])
    test_rows.append(dict(koi=name, test='joint trapezoid (shared shape)', sigma='white',
                          best_fit=f'depth {1e6*np.median(ch[:, 0]):.0f} -{1e6*q(ch[:, 0])[1]:.0f} +{1e6*q(ch[:, 0])[2]:.0f} ppm; T14 {24*np.median(ch[:, 1]):.2f} '
                                   f'-{24*q(ch[:, 1])[1]:.2f} +{24*q(ch[:, 1])[2]:.2f} h; f {m_:.3f} -{l_:.3f} +{u_:.3f}; 95% upper {np.percentile(ch[:, 2], 95):.3f}; P(f > 0.45) {np.mean(ch[:, 2] > 0.45):.4f}'))
    # ----- other conjunction: windows and local fits -----
    dXY = np.mod(tc[Y] - tc[X], P); D_, sD = float(np.median(dXY)), float(0.5*(np.percentile(dXY, 84) - np.percentile(dXY, 16)))
    halfw = min(max(1.0, 2*sD), P/2); rat = speed(X)/speed(Y)   # at most half a period: beyond that the window wraps round the orbit
    own = np.abs(((star['t'] - T0 + P/2) % P) - P/2) < 0.6*xs[1] + 0.1   # the KOI's own dips (joint T14 + margin), left out below
    templates = {'event shape': (xs[0], xs[1]*rat, xs[2]), 'V graze': (xs[0], xs[1]*rat, 0.5)}
    flat = star['pdc'].copy()
    for qq in np.unique(star['quarter']): mq = star['quarter'] == qq; flat[mq] /= np.median(flat[mq])
    beta = float(np.median([g.beta['PDCSAP'] for g in groups])); stack = {tn: {} for tn in templates}
    for n in range(int(np.floor((T_START - T0 - D_ - halfw)/P)), int(np.ceil((T_END - T0 - D_ + halfw)/P)) + 1):
        tcen = T0 + D_ + n*P
        if tcen + halfw < T_START or tcen - halfw > T_END: continue
        for tname, (dep0, T14t, ft) in templates.items():
            span = max(1.0, 3*T14t); grid = np.arange(-halfw, halfw + CAD/2, CAD); out = []
            for i0, d0 in enumerate(grid):
                c0 = tcen + d0; m = (np.abs(star['t'] - c0) < span) & ~own
                if m.sum() < 20: continue
                xx = star['t'][m] - c0; s_ = 1 - trap(xx, 0.0, 1.0, T14t, ft)
                if (s_ > 0).sum() < 0.6*T14t/CAD: continue
                A = np.stack([np.ones_like(xx), xx, xx*xx, -s_], 1); yy = flat[m]
                cc, *_ = np.linalg.lstsq(A, yy, rcond=None); rr = yy - A @ cc; sg = 1.4826*np.median(np.abs(rr - np.median(rr)))
                err = np.sqrt(np.linalg.inv(A.T @ A)[3, 3])*sg*beta; out.append((c0, cc[3], err))
                stack[tname].setdefault(i0, []).append((cc[3], err))
            row = dict(koi=name, other_conj=Y, window='single', window_centre_bkjd=round(tcen, 2), half_width_d=round(halfw, 2), template=tname,
                       template_t14_h=round(24*T14t, 2), usable_frac=round(len(out)/len(grid), 2), beta=round(beta, 2))
            if out:
                out = np.array(out); j = np.argmax(out[:, 1]/out[:, 2])
                row.update(best_centre_bkjd=round(out[j, 0], 3), best_depth_ppm=round(1e6*out[j, 1], 1), best_snr=round(out[j, 1]/out[j, 2], 2),
                           limit_3sigma_ppm=round(3e6*np.median(out[:, 2]), 1))
            oc_rows.append(row)
    for tname, (dep0, T14t, ft) in templates.items():      # all windows together, at each offset from the predicted time
        grid = np.arange(-halfw, halfw + CAD/2, CAD); comb = []
        for i0, v in stack[tname].items():
            v = np.array(v); wgt = 1/v[:, 1]**2; comb.append((grid[i0], (v[:, 0]*wgt).sum()/wgt.sum(), 1/np.sqrt(wgt.sum()), len(v)))
        if not comb: continue
        comb = np.array(comb); j = np.argmax(comb[:, 1]/comb[:, 2])
        oc_rows.append(dict(koi=name, other_conj=Y, window='all stacked', window_centre_bkjd=np.nan, half_width_d=round(halfw, 2), template=tname,
                            template_t14_h=round(24*T14t, 2), usable_frac=round(len(comb)/len(grid), 2), best_offset_d=round(comb[j, 0], 3),
                            best_depth_ppm=round(1e6*comb[j, 1], 1), best_snr=round(comb[j, 1]/comb[j, 2], 2), limit_3sigma_ppm=round(3e6*np.median(comb[:, 2]), 1),
                            n_windows=int(np.median(comb[:, 3])), beta=round(beta, 2)))
    print(f'{name}: {len(evs)} events in {len(groups)} groups; event at {X} ({offs[X][0]:+.1f} +- {offs[X][1]:.1f} d), other conjunction {Y} '
          f'{D_:.1f} +- {sD:.1f} d later; KMIN {KMIN:.3f}; a/R1 at Gaia speed {AR_X:.1f}', flush=True)

OUT = {'fits': 'tier3_dip_fits.csv', 'tests': 'tier3_dip_tests.csv', 'oc': 'tier3_other_conjunction.csv'}
if ARGS:   # one or more KOIs named: write parts, to be merged with --merge
    os.makedirs(PARTS, exist_ok=True)
    for key, rows_ in (('fits', fit_rows), ('tests', test_rows), ('oc', oc_rows)):
        for name in KOIS: pd.DataFrame([r for r in rows_ if r.get('koi') == name]).to_csv(os.path.join(PARTS, f'{key}_{name}.csv'), index=False)
else:
    for key, rows_ in (('fits', fit_rows), ('tests', test_rows), ('oc', oc_rows)): pd.DataFrame(rows_).to_csv(os.path.join(ROOT, OUT[key]), index=False)
