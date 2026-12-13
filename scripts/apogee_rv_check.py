"""Compare APOGEE DR17 visit velocities (VizieR III/286/allvis, saved by a separate curl command) with the radial-velocity curve that
a star's Gaia DR4 astrometric orbit predicts.   usage: python3 -I apogee_rv_check.py <project_dir> <kic> <visits.tsv>
Gaia's astrometric orbit fixes the size of the star's own orbit only if the companion is dark (photocentre = star); then
  K = 2 pi a sin i / (P sqrt(1-e^2)),   v(t) = gamma + K [cos(nu + omega) + e cos omega]
with the one unknown gamma (systemic velocity) and the two-fold ambiguity omega / omega+180 deg that astrometry cannot resolve.
Both choices are fitted (gamma free) and compared with a constant-velocity fit.  Visit errors: APOGEE's own, with a 0.2 km/s floor."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import results as R
OUT, KIC, TSV = sys.argv[1], int(sys.argv[2]), sys.argv[3]
L = [l.rstrip('\n').split('\t') for l in open(TSV) if l.strip() and not l.startswith('#')]; h = [x.strip() for x in L[0]]
v = pd.DataFrame([[x.strip() for x in r] for r in L[3:]], columns=h)
v = v.assign(jd=v.JD.astype(float), rv=v.VHelio.astype(float), err=np.hypot(v.e_RV.astype(float), 0.2), snr=v.SNR.astype(float)).sort_values('jd')
s = R.d[R.d.kic == KIC].iloc[0]; oo = R.orb[R.orb.source_id == s.source_id]
o = oo.loc[oo.assign(has_i=oo.inclination.notna())[['has_i', 'significance']].sort_values(['has_i', 'significance'], ascending=False).index[0]]
print(f'# KIC {KIC}: Gaia {o.solution_type}: P={o.period:.1f}+-{o.period_error:.1f} d, e={o.eccentricity:.3f}+-{o.eccentricity_error:.3f}, i={o.inclination:.1f}+-{o.inclination_error:.1f}, '
      f'omega={o.arg_periastron:.1f}+-{o.arg_periastron_error:.1f}, a={o.semi_major_axis:.4f} mas, parallax={o.parallax:.4f} mas, T_peri={o.t_periastron:.1f}+-{o.t_periastron_error:.1f} d from the Gaia reference epoch')
t = v.jd.values - 2454833.0                      # BKJD
def model(P, tp, e, w, inc, a_au, flip):
    M = 2*np.pi*(t - (R.REF_BKJD + tp))/P; E = M.copy()
    for _ in range(60): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2)); w = w + (np.pi if flip else 0)
    K = 2*np.pi*a_au*1.495978707e8*np.sin(inc)/(P*86400*np.sqrt(1-e*e))          # km/s
    return K*(np.cos(nu + w) + e*np.cos(w)), K
def fit(pred):
    wt = 1/v.err.values**2; g = np.sum(wt*(v.rv.values - pred))/wt.sum(); res = v.rv.values - pred - g
    return g, float(np.sum(wt*res**2)), float(np.sqrt(np.mean(res**2)))
a_au = o.semi_major_axis/o.parallax
g0, c0, r0 = fit(np.zeros(len(v))); n = len(v)
print(f'# {n} visits over {t.max()-t.min():.0f} d = {(t.max()-t.min())/o.period:.2f} Gaia periods; mean {g0:.2f} km/s, rms {r0:.2f} km/s, median visit error {np.median(v.err):.2f} km/s; constant velocity: chi2 = {c0:.0f} for {n-1} d.o.f.')
out = {}
for flip in (False, True):
    pred, K = model(o.period, o.t_periastron, o.eccentricity, np.radians(o.arg_periastron), np.radians(o.inclination), a_au, flip)
    g, c, r = fit(pred); out[flip] = (pred, g, c, r)
    print(f'# Gaia orbit, omega {"+180 deg" if flip else "as published"}: K = {abs(K):.2f} km/s, gamma = {g:.2f} km/s, chi2 = {c:.0f} for {n-1} d.o.f., residual rms {r:.2f} km/s')
# spread of the prediction from the Gaia errors (independent Gaussians), for the better choice of omega
best = min(out, key=lambda f: out[f][2]); rng = np.random.default_rng(3); chis = []; preds = []
for _ in range(4000):
    P = rng.normal(o.period, o.period_error); tp = rng.normal(o.t_periastron, o.t_periastron_error); e = float(np.clip(rng.normal(o.eccentricity, o.eccentricity_error), 0, 0.97))
    w = np.radians(rng.normal(o.arg_periastron, o.arg_periastron_error)); inc = np.radians(rng.normal(o.inclination, o.inclination_error))
    a = rng.normal(o.semi_major_axis, getattr(o, 'semi_major_axis_error', 0.0) if np.isfinite(getattr(o, 'semi_major_axis_error', np.nan)) else 0.0)/o.parallax
    p, _ = model(P, tp, e, w, inc, a, best); chis.append(fit(p)[1]); preds.append(p)
chis = np.array(chis); preds = np.array(preds); lo, hi = np.percentile(preds, [16, 84], axis=0)
print(f'# drawing the Gaia elements within their errors (omega {"+180" if best else "as published"}): chi2 median {np.median(chis):.0f}, lowest {chis.min():.0f}; share of draws that beat a constant velocity: {np.mean(chis < c0):.2f}')
v = v.assign(bkjd=np.round(t, 2), rv_minus_gamma=np.round(v.rv.values - out[best][1], 2), gaia_pred=np.round(out[best][0], 2), pred_16=np.round(lo, 2), pred_84=np.round(hi, 2), gaia_pred_other_omega=np.round(out[not best][0], 2))
tab = v[['bkjd', 'snr', 'rv', 'err', 'rv_minus_gamma', 'gaia_pred', 'pred_16', 'pred_84', 'gaia_pred_other_omega']].round(2)
tab.insert(0, 'kic', KIC); tab.to_csv(OUT + f'/apogee_rv_{KIC}.csv', index=False); print(tab.to_csv(index=False), end='')
