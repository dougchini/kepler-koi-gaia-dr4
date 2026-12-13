"""The three Kepler dips of KOI-5833.01 (KIC 10850327; BKJD 470.34, 910.53, 1350.69): shape fits, a test of whether depth and
duration change, instrumental checks, and a front-or-behind shape comparison.
usage: python3 -I koi5833_dips.py <project_dir>   -> koi5833_dip_fits.csv, koi5833_dip_tests.csv, koi5833_dip_baseline_scan.csv
Nothing is fetched.  Inputs: lightcurves/10850327/*.fits (Kepler long cadence), orbit_geometry.csv (R1, R2 of Gaia's minimum-mass companion).
Needs numpy, scipy, astropy, batman-package, emcee.  Random seeds are fixed.

Data: cadences within +-1.5 d of each event, quality flags as kepler_lc.DROP, PDCSAP and SAP flux.  Each model is multiplied by a
quadratic baseline in time per event, whose coefficients are solved linearly at every evaluation.  sigma = 1.4826 MAD of the residuals
of a quadratic through the points more than 0.4 d from the event; beta = red-noise factor from binning those residuals (2-4 h bins).
Models (all integrated over the 29.4-min cadence, 15 sub-samples):
  trapezoid: depth, T14, ingress fraction f = T12/T14 (0 < f <= 0.5; 0.5 = V shape), t0.
  ld_transit: opaque disc in front of a quadratically limb-darkened star (batman; u1 0.3054, u2 0.3006 from Lissauer+ 2023), circular
    orbit with P 440.1716 d, free k = R2/R1, b, a/R1 (sets the speed), t0.  Depth = model at mid-eclipse; T14, T23 from the geometry.
  behind (joint fits only): uniform companion disc hidden by the star (batman secondary eclipse), free k, b, a/R1, surface-brightness
    term fp (depth when fully hidden), t0 per event.
  front (joint fits only): ld_transit with k >= R2/R1 of Gaia's minimum-mass companion (0.23/1.45 Rsun), so only a grazing chord fits.
  'at Gaia speed': a/R1 fixed so that the crossing speed equals Gaia's sky speed at conjunction A (a/R1 177.5 from orbit_geometry.csv,
    times (1 + e sin w)/sqrt(1 - e^2) with Gaia's e and omega); otherwise a/R1 is free.
Baseline scan: depth of each event with the joint shape fixed, for windows +-1, 1.5, 2, 3 d and baseline orders 1-3.
Errors: emcee (24 walkers, 3000 steps, 1000 burned), 16th-84th percentiles, with the per-event white sigma.
Tests: joint trapezoid fits of the three events with per-event t0 and baseline: shared depth, T14 and f against free depth and T14
(shared f); and depth-only, duration-only.  Delta chi-square with chi-square p-values, with white sigma and with sigma x beta."""
import sys, os, glob, warnings, numpy as np, pandas as pd
from astropy.io import fits
from scipy.optimize import least_squares
from scipy.stats import chi2 as CHI2
import batman, emcee
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kepler_lc as K
warnings.simplefilter('ignore')
OUT = sys.argv[1]; KIC = 10850327; EVENTS = (470.34, 910.53, 1350.69); HW = 1.5; CORE = 0.4
P = 440.1716; U = [0.3054, 0.3006]; NS = 15; CAD = K.CAD
g = pd.read_csv(OUT + '/orbit_geometry.csv').set_index('kic').loc[KIC]; KMIN = float(g.r2_rsun/g.r1_rsun)
_o = pd.read_csv(OUT + '/gaia_queries/full_nss_two_body_orbit.csv'); _m = pd.read_csv(OUT + '/gaia_queries/full_match.csv')
_o = _o[_o.source_id == int(_m[_m.kic == KIC].source_id.iloc[0])].iloc[0]
# sky speed at conjunction A (as orbit_geometry.py: 2 pi a/P (1 + e sin w)/sqrt(1 - e^2)), written as the a/R1 of a circular orbit of period P
AR_GAIA = float(g.a_over_r1*(1 + _o.eccentricity*np.sin(np.radians(_o.arg_periastron)))/np.sqrt(1 - _o.eccentricity**2)*P/_o.period)

# ---------------- data ----------------
ev = []
for t0 in EVENTS:
    for fn in sorted(glob.glob(f'{OUT}/lightcurves/{KIC}/kplr*_llc.fits')):
        with fits.open(fn) as h:
            d = h[1].data; t = np.asarray(d['TIME'], float)
            if not (np.nanmin(t) < t0 < np.nanmax(t)): continue
            ok = ((d['SAP_QUALITY'] & K.DROP) == 0) & np.isfinite(d['PDCSAP_FLUX']) & np.isfinite(d['SAP_FLUX']) & np.isfinite(t) & (np.abs(t - t0) < HW)
            e = dict(event=t0, quarter=h[0].header['QUARTER'], season=h[0].header['SEASON'], channel=h[0].header['CHANNEL'], module=h[0].header['MODULE'],
                     output=h[0].header['OUTPUT'], crowdsap=h[1].header['CROWDSAP'], flfrcsap=h[1].header['FLFRCSAP'], t=t[ok],
                     rolling_band_cadences=int(((d['SAP_QUALITY'][ok] & K.ROLLING) != 0)[np.abs(t[ok] - t0) < CORE].sum()))
            for col, lab in (('PDCSAP_FLUX', 'PDCSAP'), ('SAP_FLUX', 'SAP')):
                f = np.asarray(d[col][ok], float); e[lab] = f/np.median(f)
            ev.append(e)
assert len(ev) == 3
def X_of(e): dt = e['t'] - e['event']; return np.stack([np.ones_like(dt), dt, dt*dt], 1)
def noise(e, lab):
    oot = np.abs(e['t'] - e['event']) > CORE; X = X_of(e)
    c = np.linalg.lstsq(X[oot], e[lab][oot], rcond=None)[0]; r = e[lab][oot] - X[oot] @ c; s = 1.4826*np.median(np.abs(r - np.median(r)))
    betas = []
    for nb in (4, 6, 8):          # 2.0, 2.9, 3.9 h bins of consecutive out-of-dip cadences
        m = len(r)//nb; rb = r[:m*nb].reshape(m, nb).mean(1); betas.append(np.std(rb)/(np.std(r)/np.sqrt(nb)*np.sqrt(m/(m - 1))))
    return s, max(1.0, float(np.median(betas)))
for e in ev:
    for lab in ('PDCSAP', 'SAP'): e[f'sig_{lab}'], e[f'beta_{lab}'] = noise(e, lab)
SUB = ((np.arange(NS) + 0.5)/NS - 0.5)*CAD

# ---------------- models (return relative flux, 1 out of eclipse) ----------------
def trap(t, t0, dep, T14, f):
    x = np.abs((t[:, None] + SUB[None, :]) - t0); T12 = f*T14; h23 = T14/2 - T12
    y = np.where(x <= h23, dep, np.where(x >= T14/2, 0.0, dep*(T14/2 - x)/max(T12, 1e-9)))
    return 1 - y.mean(1)
_bm = {}
def _model(t, kind, cache=True):
    key = (id(t), kind)
    if key not in _bm or not cache:
        p = batman.TransitParams(); p.t0 = float(np.median(t)); p.per = P; p.rp = 0.1; p.a = 100.0; p.inc = 89.9; p.ecc = 0.0; p.w = 90.0
        p.u = U; p.limb_dark = 'quadratic'; p.fp = 1e-3; p.t_secondary = p.t0
        m = batman.TransitModel(p, t, supersample_factor=NS if cache else 1, exp_time=CAD if cache else 0.0, transittype='secondary' if kind == 'sec' else 'primary')
        if not cache: return p, m
        _bm[key] = (p, m)
    return _bm[key]
def ldtr(t, t0, k, b, aR, cache=True):
    p, m = _model(t, 'pri', cache); p.t0, p.rp, p.a, p.inc = t0, k, aR, np.degrees(np.arccos(min(b/aR, 1.0))); return m.light_curve(p)
def behind(t, t0, k, b, aR, fp):
    p, m = _model(t, 'sec'); p.t_secondary, p.t0, p.rp, p.a, p.inc, p.fp = t0, t0 - P/2, k, aR, np.degrees(np.arccos(min(b/aR, 1.0))), fp
    return m.light_curve(p)/(1 + fp)
def durations(k, b, aR):
    si = np.sqrt(1 - (b/aR)**2); T = lambda x: P/np.pi*np.arcsin(min(1.0, np.sqrt(max(x, 0.0))/(aR*si)))
    T14 = T((1 + k)**2 - b*b); T23 = T((1 - k)**2 - b*b) if b < 1 - k else 0.0
    return T14, T23, (T14 - T23)/2/T14 if T14 > 0 else np.nan

# ---------------- fitting ----------------
def resid_event(e, lab, shape, sigscale=1.0):
    y = e[lab]; X = X_of(e) * shape[:, None]; c = np.linalg.lstsq(X, y, rcond=None)[0]
    return (y - X @ c)/(e[f'sig_{lab}']*sigscale)
def fit(fun, x0, lo, hi, nstart=1, seed=0):
    rng = np.random.default_rng(seed); best = None
    for i in range(nstart):
        x = np.array(x0, float) if i == 0 else lo + (hi - lo)*rng.uniform(size=len(lo))
        x = np.clip(x, lo + 1e-9*(hi - lo), hi - 1e-9*(hi - lo))
        r = least_squares(fun, x, bounds=(lo, hi), x_scale='jac', max_nfev=4000)
        if best is None or r.cost < best.cost: best = r
    return best.x, float(2*best.cost)
def mcmc(fun, x, lo, hi, seed, steps=3000, burn=1000, nw=24, valid=lambda p: True):
    def lnp(p):
        if np.any(p <= lo) or np.any(p >= hi) or not valid(p): return -np.inf
        return -0.5*float(np.sum(fun(p)**2))
    rng = np.random.default_rng(seed); p0 = x + 1e-4*(hi - lo)*rng.standard_normal((nw, len(x))); p0 = np.clip(p0, lo + 1e-6*(hi - lo), hi - 1e-6*(hi - lo))
    np.random.seed(seed); s = emcee.EnsembleSampler(nw, len(x), lnp); s.run_mcmc(p0, steps, progress=False)   # seed first: emcee copies numpy's state when the sampler is made (7 Dec 2026)
    return s.get_chain(discard=burn, flat=True, thin=5)
q = lambda a: (float(np.percentile(a, 50)), float(np.percentile(a, 50) - np.percentile(a, 16)), float(np.percentile(a, 84) - np.percentile(a, 50)))

rows = []; seed = 1
for e in ev:
    t, te = e['t'], e['event']; info = {k: e[k] for k in ('event', 'quarter', 'season', 'channel', 'module', 'output', 'crowdsap', 'flfrcsap', 'rolling_band_cadences')}
    for lab in ('PDCSAP', 'SAP'):
        base = dict(info, flux=lab, sigma_ppm=round(1e6*e[f'sig_{lab}']), beta=round(e[f'beta_{lab}'], 2), n=len(t))
        # trapezoid
        lo = np.array([te - 0.3, 1e-5, 0.05, 0.001]); hi = np.array([te + 0.3, 5e-3, 1.2, 0.5])
        fun = lambda p: resid_event(e, lab, trap(t, *p))
        x, c2 = fit(fun, [te, 8e-4, 0.45, 0.2], lo, hi, nstart=8, seed=seed)
        ch = mcmc(fun, x, lo, hi, seed); seed += 1
        r = dict(base, model='trapezoid', chi2=round(c2, 1), n_par=4 + 3, t0_bkjd=round(x[0], 4))
        for nm, a, sc in (('depth_ppm', ch[:, 1], 1e6), ('t14_h', ch[:, 2], 24), ('ingress_frac', ch[:, 3], 1)):
            m_, l_, u_ = q(a*sc); r.update({nm: round(m_, 3 if nm == 'ingress_frac' else 1), nm + '_err_lo': round(l_, 3 if nm == 'ingress_frac' else 1), nm + '_err_hi': round(u_, 3 if nm == 'ingress_frac' else 1)})
        r['ingress_frac_95pc_upper'] = round(float(np.percentile(ch[:, 3], 95)), 3)
        if lab == 'SAP': r.update(depth_ppm_over_crowdsap=round(r['depth_ppm']/e['crowdsap'], 1))
        rows.append(r)
        if lab == 'SAP': continue
        # limb-darkened transit (PDCSAP only)
        lo = np.array([te - 0.3, 0.005, 0.0, 10.0]); hi = np.array([te + 0.3, 0.6, 1.6, 2000.0])
        fun = lambda p: resid_event(e, lab, ldtr(t, *p))
        x, c2 = fit(fun, [te, 0.03, 0.9, 110.0], lo, hi, nstart=8, seed=seed)
        ch = mcmc(fun, x, lo, hi, seed, valid=lambda p: p[2] < 1 + p[1]); seed += 1
        sub = ch[np.random.default_rng(seed).choice(len(ch), 600, replace=False)]
        dep = np.array([1 - ldtr(np.array([p[0]]), *p, cache=False)[0] for p in sub])      # unbinned model at mid-eclipse
        du = np.array([durations(p[1], p[2], p[3]) for p in sub])
        r = dict(base, model='ld_transit', chi2=round(c2, 1), n_par=4 + 3, t0_bkjd=round(x[0], 4))
        for nm, a, sc, nd in (('depth_ppm', dep, 1e6, 1), ('t14_h', du[:, 0], 24, 1), ('ingress_frac', du[:, 2], 1, 3), ('k', ch[:, 1], 1, 4), ('b', ch[:, 2], 1, 3)):
            m_, l_, u_ = q(a*sc); r.update({nm: round(m_, nd), nm + '_err_lo': round(l_, nd), nm + '_err_hi': round(u_, nd)})
        rows.append(r)
pd.DataFrame(rows).to_csv(OUT + '/koi5833_dip_fits.csv', index=False)

# ---------------- joint tests (PDCSAP) ----------------
lab = 'PDCSAP'; T = [e['t'] for e in ev]; t0s = [e['event'] for e in ev]
def joint(shapef, sigscale):
    return lambda p: np.concatenate([resid_event(e, lab, shapef(p, i), sigscale[i]) for i, e in enumerate(ev)])
tlo = [x - 0.3 for x in t0s]; thi = [x + 0.3 for x in t0s]
specs = {   # name: (shape function, start, lo, hi)
    'shared depth, T14, f': (lambda p, i: trap(T[i], p[3 + i], p[0], p[1], p[2]), [8e-4, 0.45, 0.2] + t0s, [1e-5, 0.05, 0.001] + tlo, [5e-3, 1.2, 0.5] + thi),
    'free depth, shared T14, f': (lambda p, i: trap(T[i], p[5 + i], p[i], p[3], p[4]), [8e-4]*3 + [0.45, 0.2] + t0s, [1e-5]*3 + [0.05, 0.001] + tlo, [5e-3]*3 + [1.2, 0.5] + thi),
    'free T14, shared depth, f': (lambda p, i: trap(T[i], p[5 + i], p[0], p[1 + i], p[4]), [8e-4] + [0.45]*3 + [0.2] + t0s, [1e-5] + [0.05]*3 + [0.001] + tlo, [5e-3] + [1.2]*3 + [0.5] + thi),
    'free depth and T14, shared f': (lambda p, i: trap(T[i], p[7 + i], p[i], p[3 + i], p[6]), [8e-4]*3 + [0.45]*3 + [0.2] + t0s, [1e-5]*3 + [0.05]*3 + [0.001] + tlo, [5e-3]*3 + [1.2]*3 + [0.5] + thi),
    'front: opaque companion, k >= Gaia minimum, shared': (lambda p, i: ldtr(T[i], p[3 + i], p[0], p[1], p[2]), [max(KMIN, 0.2), 1.1, 120.0] + t0s, [KMIN, 0.0, 10.0] + tlo, [0.6, 1.6, 2000.0] + thi),
    'behind: companion hidden by star, k >= Gaia minimum, shared': (lambda p, i: behind(T[i], p[4 + i], p[0], p[1], p[2], p[3]), [0.2, 0.5, 120.0, 9e-4] + t0s, [KMIN, 0.0, 10.0, 1e-5] + tlo, [0.6, 1.6, 2000.0, 5e-3] + thi),
    'reference: small opaque body in front (any k), shared': (lambda p, i: ldtr(T[i], p[3 + i], p[0], p[1], p[2]), [0.03, 0.9, 110.0] + t0s, [0.005, 0.0, 10.0] + tlo, [0.6, 1.6, 2000.0] + thi),
    'front at Gaia speed: k >= Gaia minimum, shared': (lambda p, i: ldtr(T[i], p[2 + i], p[0], p[1], AR_GAIA), [max(KMIN, 0.2), 1.1] + t0s, [KMIN, 0.0] + tlo, [0.6, 1.6] + thi),
    'behind at Gaia speed: k >= Gaia minimum, shared': (lambda p, i: behind(T[i], p[3 + i], p[0], p[1], AR_GAIA, p[2]), [0.2, 0.9, 9e-4] + t0s, [KMIN, 0.0, 1e-5] + tlo, [0.6, 1.6, 5e-3] + thi),
}
res = {}
for sname, scl in (('white', [1.0]*3), ('beta', [e[f'beta_{lab}'] for e in ev])):
    for nm, (sf, x0, lo, hi) in specs.items():
        x, c2 = fit(joint(sf, scl), x0, np.array(lo, float), np.array(hi, float), nstart=12, seed=7)
        res[(sname, nm)] = (c2, len(x0), x)
ndat = sum(len(t) for t in T); trows = []
def test(name, null, alt):
    for sname in ('white', 'beta'):
        c0, k0, _ = res[(sname, null)]; c1, k1, _ = res[(sname, alt)]; dd = k1 - k0; dc = c0 - c1
        trows.append(dict(test=name, sigma=sname, null=null, alternative=alt, chi2_null=round(c0, 1), chi2_alt=round(c1, 1), n_data=ndat, extra_par=dd,
                          delta_chi2=round(dc, 2), p_value=float(f'{CHI2.sf(dc, dd):.3g}') if dd > 0 else np.nan, delta_bic=round(dc - dd*np.log(ndat), 2)))
test('depth and duration change', 'shared depth, T14, f', 'free depth and T14, shared f')
test('depth changes', 'shared depth, T14, f', 'free depth, shared T14, f')
test('duration changes', 'shared depth, T14, f', 'free T14, shared depth, f')
test('behind against grazing front (shape)', 'front: opaque companion, k >= Gaia minimum, shared', 'behind: companion hidden by star, k >= Gaia minimum, shared')
test('small body in front against grazing front', 'front: opaque companion, k >= Gaia minimum, shared', 'reference: small opaque body in front (any k), shared')
test('behind against grazing front, both at Gaia speed', 'front at Gaia speed: k >= Gaia minimum, shared', 'behind at Gaia speed: k >= Gaia minimum, shared')
for (sname, nm), (c2, k_, x) in res.items():     # best-fit shape parameters of each joint model, as extra rows
    trows.append(dict(test='fit: ' + nm, sigma=sname, chi2_alt=round(c2, 1), n_data=ndat, extra_par=k_, best_fit=' '.join(f'{v:.5g}' for v in x)))
# shared-shape trapezoid: posterior of the ingress fraction from all three events
sf, x0, lo, hi = specs['shared depth, T14, f']; x = res[('white', 'shared depth, T14, f')][2]
ch = mcmc(joint(sf, [1.0]*3), x, np.array(lo, float), np.array(hi, float), seed=99)
m_, l_, u_ = q(ch[:, 2]); trows.append(dict(test='joint trapezoid ingress fraction (shared shape)', sigma='white', best_fit=f'f {m_:.3f} -{l_:.3f} +{u_:.3f}; 95% upper {np.percentile(ch[:, 2], 95):.3f}; '
                                           f'P(f > 0.45) {np.mean(ch[:, 2] > 0.45):.4f}; depth {1e6*np.median(ch[:, 0]):.0f} ppm; T14 {24*np.median(ch[:, 1]):.2f} h'))
pd.DataFrame(trows).to_csv(OUT + '/koi5833_dip_tests.csv', index=False)

# ---------------- baseline scan: depth of each event against window and baseline order (shape fixed to the joint fit) ----------------
xs = res[('white', 'shared depth, T14, f')][2]; brows = []
for col, lab in (('PDCSAP_FLUX', 'PDCSAP'), ('SAP_FLUX', 'SAP')):
    for hw in (1.0, 1.5, 2.0, 3.0):
        for order in (1, 2, 3):
            r = dict(flux=lab, half_window_d=hw, baseline_order=order)
            for i, te in enumerate(EVENTS):
                for fn in sorted(glob.glob(f'{OUT}/lightcurves/{KIC}/kplr*_llc.fits')):
                    with fits.open(fn) as h:
                        d = h[1].data; tt = np.asarray(d['TIME'], float)
                        if not (np.nanmin(tt) < te < np.nanmax(tt)): continue
                        ok = ((d['SAP_QUALITY'] & K.DROP) == 0) & np.isfinite(d[col]) & np.isfinite(tt) & (np.abs(tt - te) < hw)
                        t = tt[ok]; y = np.asarray(d[col][ok], float)/np.median(d[col][ok])
                Xb = np.stack([(t - te)**j for j in range(order + 1)], 1); t0f = xs[3 + i]
                def rr(p):
                    A = Xb*trap(t, p[1], p[0], xs[1], xs[2])[:, None]; c = np.linalg.lstsq(A, y, rcond=None)[0]; return y - A @ c
                r[f'depth_ppm_{te}'] = round(1e6*least_squares(rr, [8e-4, t0f], bounds=([0, t0f - 0.1], [5e-3, t0f + 0.1])).x[0])
            brows.append(r)
pd.DataFrame(brows).to_csv(OUT + '/koi5833_dip_baseline_scan.csv', index=False)
print(f'{len(rows)} single-event fits, {len(trows)} test rows; companion k lower bound {KMIN:.3f}')
