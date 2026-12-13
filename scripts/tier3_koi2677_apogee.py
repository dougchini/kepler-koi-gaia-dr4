"""KOI-2677.01 (KIC 9958387): the dips refitted at the crossing speed of the APOGEE orbit, in place of Gaia's.
usage: python3 -I scripts/tier3_koi2677_apogee.py <repo_root>   -> tier3_koi2677_apogee.csv (one row per fit or derived number)
Nothing is fetched.  Inputs: lightcurves/9958387/ (Kepler long cadence, 18 files, committed), cache/archive_filter/nea_cumulative_koi.csv
(ephemeris), tier2.csv (R1 1.70, M1 1.27, Berger+ 2020), tier3_rv.csv (APOGEE DR17 visits), tier3_dip_tests.csv (Gaia-speed fits, for
the check), other_queries/lissauer23/Table_1.txt (u1, u2), other_queries/viz_mann15_stars.tsv.  Needs batman-package, emcee, scipy.

Events, windows, baselines, noise, the trapezoid and the batman models are those of scripts/tier3_dips.py (code copied unchanged;
fit(), mcmc(), trap(), Batman and Group).  Fits of the six dips together (PDCSAP, one t0 offset per dip, quadratic baseline per window):
  free trapezoid (shared depth, T14, f), front companion (k >= KMIN), behind (k >= KMIN, hidden depth fp <= 0.5), small body in front
  (k >= 0.005), each with a/R1 fixed to one crossing speed; and 'behind, speed free' (a/R1 free, KMIN of APOGEE's mass), to say how far
  the dip shape is from APOGEE's speed.  White sigma and sigma x beta, as tier3_dips.py.
Speeds.  'Gaia' reproduces tier3_dips.py (a/R1 175.1, KMIN 0.2128) as a check.  'APOGEE': the APOGEE-only orbit of tier3_screen.py
(refitted here from tier3_rv.csv by the same least squares: P 237.72, e 0.456, omega 329.5 for the primary, K1 10.58), dips at the
conjunction with the companion behind (nu + omega = 270 deg), where the sky speed is (1 - e sin w)/sqrt(1 - e^2) = 1.383 x circular;
a/R1 = a(M1 + m2, P_APOGEE)/R1 x 1.383 x P_Kepler/P_APOGEE.  m2 = 0.383 Msun, the APOGEE minimum (sin i = 1; the dips need i near 90).
KMIN = Mann+ 2015 radius of that mass / R1; the fits are also given with Gaia's KMIN (0.2128) for comparison.
Uncertainty of the speed: 4000 draws from the APOGEE fit covariance (P, t_p, sqrt(e) sin w, sqrt(e) cos w, K1, gamma).
'behind' at APOGEE speed is sampled with emcee (as tier3_dips.mcmc: 2000 steps, 700 burned) for k, b and fp.
The other conjunction (companion in front, 59.4 d after the dips): same inclination, so b_front = b_dips x r_front/r_dips with
r_front/r_dips = (1 - e sin w)/(1 + e sin w) (1.60); a graze happens if b_front < 1 + k.  Its depth is computed with the front model
(opaque disc k at b_front, limb-darkened star) at the speed there ((1 + e sin w)/sqrt(1 - e^2) x circular), divided by 1 + fp
(the companion's own light dilutes it), for every posterior draw combined with an orbit draw."""
import sys, os, glob, warnings, numpy as np, pandas as pd
from astropy.io import fits
from scipy.optimize import least_squares
import batman, emcee
ROOT = os.path.abspath(sys.argv[1]); sys.path.insert(0, os.path.join(ROOT, 'scripts'))
import kepler_lc as K
warnings.simplefilter('ignore')
O = os.path.join(ROOT, 'other_queries'); NAME = 'K02677.01'; KIC = 9958387
CAD = K.CAD; NS = 15; SUB = ((np.arange(NS) + 0.5)/NS - 0.5)*CAD; RSUN_AU = 1/215.032; JD_REF = 2457936.875; G_SI = 6.674e-11; MSUN = 1.989e30

koi = pd.read_csv(os.path.join(ROOT, 'cache', 'archive_filter', 'nea_cumulative_koi.csv')).set_index('kepoi_name')
t2 = pd.read_csv(os.path.join(ROOT, 'tier2.csv'), dtype={'source_id': str})
LD = {}
for l in open(os.path.join(O, 'lissauer23', 'Table_1.txt')):
    if len(l) > 551 and l[:8].strip().isdigit():
        LD[f'K{float(l[9:16]):08.2f}'] = [float(l[164:170]), float(l[171:178])]
def vizier_tsv(path):
    rows = [l.rstrip('\n').split('\t') for l in open(path) if l.strip() and not l.startswith('#')]
    return pd.DataFrame([[x.strip() for x in r] for r in rows[3:]], columns=[x.strip() for x in rows[0]])
mn = vizier_tsv(O + '/viz_mann15_stars.tsv')
for c_ in ('Fbol', 'Teff', 'R', 'M', 'gmag', 'rmag'): mn[c_] = pd.to_numeric(mn[c_], errors='coerce')
mn = mn.dropna(subset=['Fbol', 'Teff', 'R', 'M', 'gmag', 'rmag']); C_R = np.polyfit(mn.M, mn.R, 2); M_LO, M_HI = float(mn.M.min()), float(mn.M.max())
r2_of = lambda m: float(np.polyval(C_R, float(np.clip(m, M_LO, M_HI))))

# ---------- copied from tier3_dips.py (unchanged except where marked in mcmc) ----------
def load_star(kic):
    cols = {k: [] for k in ('t', 'pdc', 'sap', 'qual', 'quarter', 'season', 'channel', 'module', 'output', 'crowdsap', 'flfrcsap')}
    for fn in sorted(glob.glob(f'{ROOT}/lightcurves/{kic}/kplr*_llc.fits')):
        with fits.open(fn) as h:
            d = h[1].data; t = np.asarray(d['TIME'], float)
            ok = ((d['SAP_QUALITY'] & K.DROP) == 0) & np.isfinite(d['PDCSAP_FLUX']) & np.isfinite(d['SAP_FLUX']) & np.isfinite(t)
            n = ok.sum(); cols['t'].append(t[ok]); cols['pdc'].append(np.asarray(d['PDCSAP_FLUX'][ok], float)); cols['sap'].append(np.asarray(d['SAP_FLUX'][ok], float))
            cols['qual'].append(np.asarray(d['SAP_QUALITY'][ok]))
            for k_ in ('quarter', 'season', 'channel', 'module', 'output'): cols[k_].append(np.full(n, h[0].header[k_.upper()]))
            cols['crowdsap'].append(np.full(n, h[1].header['CROWDSAP'])); cols['flfrcsap'].append(np.full(n, h[1].header['FLFRCSAP']))
    s = {k: np.concatenate(v) for k, v in cols.items()}; o = np.argsort(s['t'])
    return {k: v[o] for k, v in s.items()}

class Group:
    def __init__(self, star, events, T14k, HW, label):
        self.label = label; self.events = events; dt, x, y, ys, w = [], [], [], [], []
        core = 0.75*T14k + 0.05; self.core = core
        for i, te in enumerate(events):
            m = np.abs(star['t'] - te) < HW
            tt = star['t'][m]; dt.append(tt - te); x.append(tt - te); y.append(star['pdc'][m]/np.median(star['pdc'][m])); ys.append(star['sap'][m]/np.median(star['sap'][m]))
            w.append(np.full(m.sum(), i))
        self.dt = np.concatenate(dt); self.x = np.concatenate(x); self.y = {'PDCSAP': np.concatenate(y), 'SAP': np.concatenate(ys)}; self.w = np.concatenate(w)
        self.start = np.flatnonzero(np.r_[True, np.diff(self.w) != 0]); self.nw = len(events)
        self.xp = np.stack([self.x**k for k in range(5)])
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
    nw = max(nw, 2*len(x) + 2)
    def lnp(p):
        if np.any(p <= lo) or np.any(p >= hi): return -np.inf
        return -0.5*float(np.sum(fun(p)**2))
    rng = np.random.default_rng(seed); p0 = np.clip(x + 1e-4*(hi - lo)*rng.standard_normal((nw, len(x))), lo + 1e-6*(hi - lo), hi - 1e-6*(hi - lo))
    np.random.seed(seed); s = emcee.EnsembleSampler(nw, len(x), lnp); s.run_mcmc(p0, steps, progress=False)
    return s.get_chain(discard=burn, flat=True, thin=5)
# one change from tier3_dips.mcmc: the global seed is set before the sampler is made, because emcee copies np.random's state when
# the sampler is created; tier3_dips.py seeds after that, so its emcee chains differ from run to run (its least-squares fits do not).
q = lambda a: (float(np.percentile(a, 50)), float(np.percentile(a, 50) - np.percentile(a, 16)), float(np.percentile(a, 84) - np.percentile(a, 50)))
# ---------- end of copied code ----------

# ---------- APOGEE-only orbit (as tier3_screen.py) ----------
def vel(t, P, tp, e, w, K_, g):
    M = 2*np.pi*(t - (JD_REF + tp))/P; E = M.copy()
    for _ in range(60): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    nu = 2*np.arctan2(np.sqrt(1 + e)*np.sin(E/2), np.sqrt(1 - e)*np.cos(E/2)); w = np.radians(w)
    return g + K_*(np.cos(nu + w) + e*np.cos(w))
rv = pd.read_csv(os.path.join(ROOT, 'tier3_rv.csv')); rv = rv[(rv.kic == KIC) & (rv.catalogue == 'APOGEE DR17')]
jd, v, ev = rv.jd.values, rv.rv_kms.values, rv.rv_err_kms.values
def res(qq):
    P_, tp_, se_, ce_, K_, g_ = qq; e_ = min(se_**2 + ce_**2, 0.95); w_ = np.degrees(np.arctan2(se_, ce_)); return (v - vel(jd, P_, tp_, e_, w_, K_, g_))/ev
e0, w0 = 0.456, np.radians(329.5)
f = least_squares(res, [237.72, -38.78, np.sqrt(e0)*np.sin(w0), np.sqrt(e0)*np.cos(w0), 10.58, 7.14], x_scale=[1.0, 5.0, 0.1, 0.1, 1.0, 1.0])
cov = np.linalg.pinv(f.jac.T @ f.jac)*max(2*f.cost/(len(v) - 6), 1.0)
P_A, tp_A, se, ce, K1, gam = f.x; E_A = se**2 + ce**2; W_A = np.arctan2(se, ce)
draws = np.random.default_rng(5).multivariate_normal(f.x, cov, 4000)
e_d = draws[:, 2]**2 + draws[:, 3]**2; w_d = np.arctan2(draws[:, 2], draws[:, 3])

kk = koi.loc[NAME]; P = float(kk.koi_period); T0 = float(kk.koi_time0bk); T14k = float(kk.koi_duration)/24; D0 = float(kk.koi_depth)*1e-6
HW = float(np.clip(3*T14k, 0.5, 1.5)); tr = t2[(t2.kepoi_name == NAME) & (t2.gaia_table == 'orbit')].iloc[0]; R1, M1 = float(tr.r1_rsun), float(tr.m1_msun)
fm = P_A*86400*(K1*1e3)**3*(1 - E_A**2)**1.5/(2*np.pi*G_SI)/MSUN; mm_ = np.linspace(0.01, 3, 30000); M2 = float(mm_[np.argmin(np.abs(mm_**3/(M1 + mm_)**2 - fm))])
circ = lambda m2, Pd: ((M1 + m2)*(Pd/365.25)**2)**(1/3)/RSUN_AU/R1
sp_dips = lambda e, w: (1 - e*np.sin(w))/np.sqrt(1 - e**2)       # companion behind: nu + omega = 270 deg (primary's omega)
sp_front = lambda e, w: (1 + e*np.sin(w))/np.sqrt(1 - e**2)
sep_ratio = lambda e, w: (1 - e*np.sin(w))/(1 + e*np.sin(w))     # r_front / r_dips
AR_AP = circ(M2, P_A)*sp_dips(E_A, W_A)*P/P_A
ar_draw = circ(M2, draws[:, 0])*sp_dips(e_d, w_d)*P/draws[:, 0]
KMIN_AP = r2_of(M2)/R1; KMIN_G = 0.2128; AR_G = 175.1
rows = [dict(item='APOGEE orbit', value=f'P {P_A:.3f} d; e {E_A:.4f}; omega {np.degrees(W_A) % 360:.2f} deg; K1 {K1:.3f} km/s; m2_min {M2:.3f} Msun; '
             f'speed at dips {sp_dips(E_A, W_A):.4f} x circular (16-84%: {np.percentile(sp_dips(e_d, w_d), 16):.4f}-{np.percentile(sp_dips(e_d, w_d), 84):.4f}); '
             f'a/R1 circular {circ(M2, P_A):.2f}; a/R1 at APOGEE speed {AR_AP:.2f} (16-84%: {np.percentile(ar_draw, 16):.2f}-{np.percentile(ar_draw, 84):.2f}); '
             f'KMIN {KMIN_AP:.4f}; r_front/r_dips {sep_ratio(E_A, W_A):.4f} (16-84%: {np.percentile(sep_ratio(e_d, w_d), 16):.4f}-{np.percentile(sep_ratio(e_d, w_d), 84):.4f}); '
             f'speed ratio dips/front {sp_dips(E_A, W_A)/sp_front(E_A, W_A):.4f}')]
print(rows[0]['value'], flush=True)

# ---------- the six dips ----------
star = load_star(KIC); evs = []
for te in T0 + P*np.arange(np.ceil((star['t'][0] - T0)/P), np.floor((star['t'][-1] - T0)/P) + 1):
    dt = star['t'] - te; nin = (np.abs(dt) < T14k/2).sum()
    if nin >= 0.6*T14k/CAD and ((dt > T14k) & (dt < HW)).sum() >= 0.3*(HW - T14k)/CAD and ((dt < -T14k) & (dt > -HW)).sum() >= 0.3*(HW - T14k)/CAD:
        evs.append(float(te))
groups = [Group(star, [te], T14k, HW, f'{te:.3f}') for te in evs]; NG = len(groups); lab = 'PDCSAP'
BM = [Batman(g.dt, P, LD[NAME]) for g in groups]; tw = min(0.3, max(0.05, 0.5*T14k)); t0lo, t0hi, t00 = [-tw]*NG, [tw]*NG, [0.0]*NG
ndat = sum(len(g.dt) for g in groups)
def joint(sh, scale):
    return lambda p: np.concatenate([g.resid(sh(p, i), lab, scale[i]) for i, g in enumerate(groups)])
def specs(AR, KMIN):
    return {
        'free trapezoid': (lambda p, i: trap(groups[i].dt, p[3 + i], p[0], p[1], p[2]), [D0, T14k, 0.2] + t00, [1e-6, 0.2*T14k, 0.001] + t0lo, [0.05, 3*T14k, 0.5] + t0hi),
        'front companion': (lambda p, i: BM[i].front(p[2 + i], p[0], p[1], AR), [max(KMIN, 0.05)*1.01, 1.0] + t00, [KMIN, 0.0] + t0lo, [0.9, 1.9] + t0hi),
        'behind': (lambda p, i: BM[i].behind(p[3 + i], p[0], p[1], AR, p[2]), [max(KMIN, 0.05)*1.01, 0.5, D0] + t00, [KMIN, 0.0, 1e-6] + t0lo, [0.9, 1.9, 0.5] + t0hi),
        'small body': (lambda p, i: BM[i].front(p[2 + i], p[0], p[1], AR), [max(np.sqrt(D0), 0.006), 0.5] + t00, [0.005, 0.0] + t0lo, [0.9, 1.9] + t0hi),
        'behind, speed free': (lambda p, i: BM[i].behind(p[4 + i], p[0], p[1], p[3], p[2]), [max(KMIN, 0.05)*1.01, 0.5, D0, AR] + t00, [KMIN, 0.0, 1e-6, 2.0] + t0lo, [0.9, 1.9, 0.5, 3000.0] + t0hi)}
res_ = {}
for speed, AR, KMIN in (('Gaia (check)', AR_G, KMIN_G), ('APOGEE', AR_AP, KMIN_AP), ('APOGEE, Gaia KMIN', AR_AP, KMIN_G)):
    for sname, scl in (('white', [1.0]*NG), ('beta', [g.beta[lab] for g in groups])):
        for nm, (sf, x0, lo, hi) in specs(AR, KMIN).items():
            if nm == 'free trapezoid' and speed != 'Gaia (check)': continue
            if nm == 'behind, speed free' and speed != 'APOGEE': continue
            x, c2 = fit(joint(sf, scl), x0, np.array(lo, float), np.array(hi, float), nstart=10, seed=7)
            res_[(speed, sname, nm)] = (c2, x)
            kb = {'free trapezoid': f'depth {1e6*x[0]:.0f} ppm; T14 {24*x[1]:.2f} h; f {x[2]:.3f}',
                  'front companion': f'k {x[0]:.4f}; b {x[1]:.4f}', 'small body': f'k {x[0]:.4f}; b {x[1]:.4f}',
                  'behind': f'k {x[0]:.4f}; b {x[1]:.4f}; hidden depth fp {1e6*x[2]:.0f} ppm',
                  'behind, speed free': f'k {x[0]:.4f}; b {x[1]:.4f}; hidden depth fp {1e6*x[2]:.0f} ppm; a/R1 {x[3]:.1f} ({x[3]/AR:.3f} x APOGEE speed)'}[nm]
            rows.append(dict(item=f'fit at {speed} speed: {nm}', sigma=sname, a_over_r1=round(AR, 2), kmin=round(KMIN, 4), n_data=ndat, n_par=len(x0), chi2=round(c2, 1), value=kb))
            print(f'{speed:18s} {sname:5s} {nm:16s} a/R1 {AR:6.1f} chi2 {c2:7.1f}  {kb}', flush=True)

# ---------- behind at APOGEE speed: posterior; graze at the other conjunction ----------
sf, x0, lo, hi = specs(AR_AP, KMIN_AP)['behind']; xb = res_[('APOGEE', 'white', 'behind')][1]
ch = mcmc(joint(sf, [1.0]*NG), xb, np.array(lo, float), np.array(hi, float), seed=21)
kq, bq, fq = q(ch[:, 0]), q(ch[:, 1]), q(1e6*ch[:, 2])
rows.append(dict(item='behind at APOGEE speed, emcee (white)', sigma='white', a_over_r1=round(AR_AP, 2), kmin=round(KMIN_AP, 4),
                 value=f'k {kq[0]:.4f} -{kq[1]:.4f} +{kq[2]:.4f}; b {bq[0]:.4f} -{bq[1]:.4f} +{bq[2]:.4f}; fp {fq[0]:.0f} -{fq[1]:.0f} +{fq[2]:.0f} ppm; '
                       f'k 95% range {np.percentile(ch[:, 0], 2.5):.4f}-{np.percentile(ch[:, 0], 97.5):.4f}; b 95% range {np.percentile(ch[:, 1], 2.5):.4f}-{np.percentile(ch[:, 1], 97.5):.4f}; '
                       f'fully hidden (b + k <= 1) {np.mean(ch[:, 1] + ch[:, 0] <= 1):.3f}'))
print(rows[-1]['value'], flush=True)
rng = np.random.default_rng(3); idx = rng.integers(0, len(draws), len(ch))
sr = sep_ratio(e_d[idx], w_d[idx]); bF = ch[:, 1]*sr; graze = bF < 1 + ch[:, 0]
AR_F = circ(M2, draws[idx, 0])*sp_front(e_d[idx], w_d[idx])*P/draws[idx, 0]
tg = np.linspace(-1.5, 1.5, 3001); bmF = Batman(tg, P, LD[NAME]); dep = np.zeros(len(ch)); dur = np.zeros(len(ch))
for j in np.flatnonzero(graze):
    lc = bmF.front(0.0, ch[j, 0], bF[j], AR_F[j])/1.0; blk = 1 - lc
    dep[j] = blk.max()/(1 + ch[j, 2]); dur[j] = 24*(tg[1] - tg[0])*(blk > 0).sum()
xbf = np.array([xb[0], xb[1]*sep_ratio(E_A, W_A)]); best_graze = xbf[1] < 1 + xbf[0]
rows.append(dict(item='other conjunction (companion in front), from the behind fit at APOGEE speed', sigma='white',
                 value=f'best fit: b_front {xbf[1]:.3f} against 1 + k = {1 + xbf[0]:.3f} -> {"graze" if best_graze else "no graze"}; '
                       f'posterior with orbit draws: b_front {q(bF)[0]:.3f} -{q(bF)[1]:.3f} +{q(bF)[2]:.3f}; (b_front - 1 - k) {q(bF - 1 - ch[:, 0])[0]:.3f} -{q(bF - 1 - ch[:, 0])[1]:.3f} +{q(bF - 1 - ch[:, 0])[2]:.3f}; '
                       f'P(graze) {graze.mean():.4f} ({graze.sum()} of {len(graze)} draws); '
                       + (f'if grazing: depth median {1e6*np.median(dep[graze]):.0f} ppm (84th pct {1e6*np.percentile(dep[graze], 84):.0f}, 97.5th {1e6*np.percentile(dep[graze], 97.5):.0f}), '
                          f'duration median {np.median(dur[graze]):.1f} h; over all draws P(depth > 50 ppm) {np.mean(dep > 50e-6):.3f}, P(depth > 100 ppm) {np.mean(dep > 100e-6):.3f}'
                          if graze.any() else 'no draw grazes')))
print(rows[-1]['value'], flush=True)
pd.DataFrame(rows).to_csv(os.path.join(ROOT, 'tier3_koi2677_apogee.csv'), index=False)
