"""KOI-2677.01 (KIC 9958387): independent refit of the six Kepler dips and of the APOGEE velocities.

This is the review check behind the KOI-2677.01 column of Table 1 in the Research Note "Two Kepler planet candidates that
Gaia DR4 shows to be binary stars" (Douglas Chini). Claude wrote this code.

usage: python3 -I notes/koi2677_review.py <folder>      (prints only; about 3 minutes)
Reads <folder>/lightcurves/9958387/kplr*_llc.fits and <folder>/tier3_rv.csv. Needs numpy, pandas, scipy, astropy.

Where it comes from. The code below is copied from the cells of two review notebooks in the private working repository
(commit 48522e0), which also hold work on other stars and are not released:
  Parts 1 to 4: notes/bulk_sb1_review.ipynb, sections 3 and 4 (review of 7 December 2026), cells 18, 20, 22 (its part A), 24, 26.
  Part 5:       notes/paper_figures.ipynb, the cell "Figure 2, KOI-2677.01, step 1" (7 December 2026).
Changes made for this file, and no others:
  - the folder comes from the command line instead of a fixed path, and numpy and pandas are imported here;
  - lines that only saved scratch files or prepared arrays for a figure are removed;
  - parts B and C of cell 22, which concern other stars, are removed;
  - two definitions that the notebook made in earlier cells are placed where they are first needed: the velocity table
    (rv, cell 12) and kepM (cell 14);
  - a heading is printed before each part.
Part 5 defines its own copies of the Part 1 functions, as the notebook cell did.

In the note's Table 1:
  Part 1: 1,598 ppm and 10.3 h; chi-squared 1,029.8 (companion behind) against 1,028.9 (free trapezoid);
          companion star in front, 5,002.8 - 1,029.8 = 3,973; small body in front, 1,260.4 - 1,029.8 = 231 (rounded).
  Part 2: the companion 87 to 94% covered (max_hidden_frac at k 0.25 and at the best fit); the fit improving with a
          crossing about 5% faster.
  Part 3: no dip at the other conjunction; 3-sigma limits 52 to 99 ppm.
  Part 4: the APOGEE orbit, 21 visits: P 237.72 d, e 0.456, K 10.58 km/s.
  Part 5: a companion star in front fits best at 1.5 stellar radii per day, 2.7 times slower than the APOGEE orbit's
          4.106; with the period fixed at Kepler's, the conjunction with the companion in front comes 59.6 d after the dips."""
import sys
import numpy as np, pandas as pd
R = sys.argv[1]


# ==============================================================================================================
# Part 1: the six dips at the APOGEE crossing speed (cell 18)
# ==============================================================================================================
print('\n===== Part 1: the six dips at the APOGEE crossing speed (cell 18) =====')
import glob, os, json, time
from astropy.io import fits
from scipy.optimize import least_squares
tic = time.time()
KIC = '9958387'; P2677 = 237.787237; T0B = 2455029.971 - 2454833.0
EV = [T0B + n*P2677 for n in range(6)]
CAD = 0.0204340; NS = 11; SUB = ((np.arange(NS)+0.5)/NS - 0.5)*CAD
LC = []
for fn in sorted(glob.glob(f'{R}/lightcurves/{KIC}/kplr*_llc.fits')):
    with fits.open(fn) as h:
        d = h[1].data
        LC.append(dict(q=h[0].header['QUARTER'], t=np.asarray(d['TIME'], float), pdc=np.asarray(d['PDCSAP_FLUX'], float), sap=np.asarray(d['SAP_FLUX'], float), qual=np.asarray(d['SAP_QUALITY'], int)))
print('files', len(LC), 'quarters', [l['q'] for l in LC])
def window(tc, hw, col='pdc'):
    for l in LC:
        t = l['t']
        if np.nanmin(t) < tc < np.nanmax(t):
            bad = (l['qual'] & (1|2|4|8|32|128|256)) != 0
            ok = np.isfinite(t) & np.isfinite(l[col]) & ~bad & (np.abs(t-tc) < hw)
            return t[ok], l[col][ok]/np.nanmedian(l[col][ok]), l['q']
def design(t, tc, order): return np.stack([(t-tc)**j for j in range(order+1)], 1)
def prep(hw=1.5, order=2, col='pdc', core=0.42):
    out = []
    for tc in EV:
        t, y, q = window(tc, hw, col); X = design(t, tc, order); oot = np.abs(t-tc) > core
        r = y[oot] - X[oot] @ np.linalg.lstsq(X[oot], y[oot], rcond=None)[0]; sig = 1.4826*np.median(np.abs(r-np.median(r)))
        b = []
        for nb in (4, 6, 8):
            mm = len(r)//nb; rb = r[:mm*nb].reshape(mm, nb).mean(1); b.append(np.std(rb, ddof=1)/(np.std(r, ddof=1)/np.sqrt(nb)))
        out.append(dict(tc=tc, t=t, y=y, X=X, sig=sig, q=q, beta=max(1.0, float(np.median(b)))))
    return out
def resid(y, X, shape, sig):
    A = X*shape[:, None]; c = np.linalg.lstsq(A, y, rcond=None)[0]; return (y - A@c)/sig
def trap(t, t0, dep, T14, f):
    x = np.abs(t[:, None]+SUB[None, :]-t0); T12 = max(f*T14, 1e-9); return 1 - np.clip((T14/2-x)/T12, 0, 1).mean(1)*dep
U1, U2 = 0.32, 0.30      # my pick for a 6,150 K, log g 4.05 star in the Kepler band
_x, _w = np.polynomial.legendre.leggauss(48)
def hidden_frac(s, k):
    s = np.asarray(s, float); out = np.zeros_like(s); full = s <= 1-k; part = (s < 1+k) & ~full; out[full] = 1.0; sp = s[part]
    A = k*k*np.arccos(np.clip((sp*sp+k*k-1)/(2*sp*k), -1, 1)) + np.arccos(np.clip((sp*sp+1-k*k)/(2*sp), -1, 1)) - 0.5*np.sqrt(np.clip((-sp+k+1)*(sp+k-1)*(sp-k+1)*(sp+k+1), 0, None))
    out[part] = A/(np.pi*k*k); return out
def blocked_frac(s, k, u1=U1, u2=U2):
    s = np.asarray(s, float); out = np.zeros_like(s); on = s < 1+k
    sp = s[on]; lo = np.clip(sp-k, 0, 1); hi = np.minimum(1.0, sp+k); c = (lo+hi)/2; h = (hi-lo)/2
    phi = (np.pi/2)*_x[None, :]; r = c[:, None]+h[:, None]*np.sin(phi); jac = h[:, None]*np.cos(phi)*(np.pi/2)*_w[None, :]
    mu = np.sqrt(np.clip(1-r*r, 0, 1)); I = 1-u1*(1-mu)-u2*(1-mu)**2
    with np.errstate(divide='ignore', invalid='ignore'): ca = (r*r+sp[:, None]**2-k*k)/(2*r*sp[:, None])
    al = np.where(r <= k-sp[:, None], np.pi, np.arccos(np.clip(np.nan_to_num(ca, nan=1.0, posinf=1.0, neginf=-1.0), -1, 1)))
    out[on] = (I*2*r*al*jac).sum(1)/(np.pi*(1-u1/3-u2/6)); return out
assert abs(blocked_frac(np.array([0.0]), 0.1, 0, 0)[0]-0.01) < 1e-6 and abs(hidden_frac(np.array([1.0]), 1e-3)[0]-0.5) < 1e-3
def sep(t, t0, b, v): return np.sqrt(b*b + (v*(t[:, None]+SUB[None, :]-t0))**2)
def m_behind(t, t0, k, b, v, fp): s = sep(t, t0, b, v); return 1 - fp*hidden_frac(s.ravel(), k).reshape(s.shape).mean(1)
def m_front(t, t0, k, b, v): s = sep(t, t0, b, v); return 1 - blocked_frac(s.ravel(), k).reshape(s.shape).mean(1)
def best(fun, x0, lo, hi, n=8, seed=3):
    rg = np.random.default_rng(seed); bb = None; lo = np.array(lo, float); hi = np.array(hi, float)
    for i in range(n):
        x = np.array(x0, float) if i == 0 else lo + (hi-lo)*rg.uniform(size=len(lo))
        if i > 0: x[-6:] = x0[-6:]
        r = least_squares(fun, np.clip(x, lo+1e-9, hi-1e-9), bounds=(lo, hi), x_scale='jac')
        if bb is None or r.cost < bb.cost: bb = r
    return bb.x, 2*bb.cost
def jf(D, sf, red=False): return lambda p: np.concatenate([resid(e['y'], e['X'], sf(p, i, e['t']), e['sig']*(e['beta'] if red else 1)) for i, e in enumerate(D)])
VA = 2*np.pi/P2677*155.41; VG = 2*np.pi/P2677*175.1    # crossing speed in stellar radii per day: APOGEE orbit, Gaia orbit
t0s = list(EV); tlo = [x-0.15 for x in EV]; thi = [x+0.15 for x in EV]
def fits_all(D, v, kmin, red=False, n=8):
    out = {}
    x, c = best(jf(D, lambda p, i, t: trap(t, p[3+i], p[0], p[1], p[2]), red), [1.6e-3, 0.43, 0.33]+t0s, [1e-5, 0.1, 0.001]+tlo, [1e-2, 1.2, 0.5]+thi, n=n); out['free trapezoid'] = (x, c)
    x, c = best(jf(D, lambda p, i, t: m_behind(t, p[3+i], p[0], p[1], v, p[2]), red), [kmin*1.02, 0.8, 1.8e-3]+t0s, [kmin, 0, 1e-5]+tlo, [0.9, 1.9, 0.5]+thi, n=n); out['behind'] = (x, c)
    x, c = best(jf(D, lambda p, i, t: m_front(t, p[2+i], p[0], p[1], v), red), [kmin*1.02, 1.1]+t0s, [kmin, 0]+tlo, [0.9, 1.9]+thi, n=n+4); out['front companion'] = (x, c)
    x, c = best(jf(D, lambda p, i, t: m_front(t, p[2+i], p[0], p[1], v), red), [0.04, 0.7]+t0s, [0.005, 0]+tlo, [0.1, 1.2]+thi, n=n); out['small body in front'] = (x, c)
    x, c = best(jf(D, lambda p, i, t: m_behind(t, p[4+i], p[0], p[1], p[2], p[3]), red), [0.3, 0.65, v*1.25, 1.6e-3]+t0s, [kmin, 0, 0.5, 1e-5]+tlo, [0.9, 1.9, 20, 0.5]+thi, n=n); out['behind, speed free'] = (x, c)
    return out
def show(tag, F, v):
    print('\n'+tag); 
    for kname, (x, c) in F.items():
        if kname == 'free trapezoid': dsc = 'depth %.0f ppm, T14 %.2f h, ingress fraction %.3f' % (1e6*x[0], 24*x[1], x[2])
        elif kname == 'behind': dsc = 'k %.3f, b %.3f, hidden depth %.0f ppm' % (x[0], x[1], 1e6*x[2])
        elif kname == 'behind, speed free': dsc = 'k %.3f, b %.3f, speed %.2f x the fixed one (a/R1 %.1f), hidden depth %.0f ppm' % (x[0], x[1], x[2]/v, x[2]/v*(155.41 if v == VA else 175.1), 1e6*x[3])
        else: dsc = 'k %.4f, b %.3f' % (x[0], x[1])
        print('  %-22s chi2 %8.1f   %s' % (kname, c, dsc))
D = prep(); n = sum(len(e['t']) for e in D)
print('n =', n, '; per window:', [len(e['t']) for e in D], '; sigma ppm', [round(1e6*e['sig']) for e in D], '; red-noise factors', [round(e['beta'], 2) for e in D])
FA = fits_all(D, VA, 0.2319); show('APOGEE speed (a/R1 155.41), k >= 0.2319, PDCSAP, +-1.5 d, quadratic baseline, white errors', FA, VA)
FAr = fits_all(D, VA, 0.2319, red=True); show('same, errors x red-noise factor', FAr, VA)
FG = fits_all(D, VG, 0.2128); show('Gaia speed (a/R1 175.1), k >= 0.2128, white errors', FG, VG)
print('took %.0f s' % (time.time()-tic))


# ==============================================================================================================
# Part 2: range of k and b, and the fit against crossing speed (cell 20)
# ==============================================================================================================
print('\n===== Part 2: range of k and b, and the fit against crossing speed (cell 20) =====')
tic = time.time(); RHO = 1.6016   # r_front / r_dips from the APOGEE orbit (session: 1.587-1.617); checked below
e_, w_ = 0.4557, np.radians(329.50); print('ratio of separations, front/behind conjunction: (1 - e sin w)/(1 + e sin w) = %.4f; speed at the dips / circular = %.4f' % ((1-e_*np.sin(w_))/(1+e_*np.sin(w_)), (1-e_*np.sin(w_))/np.sqrt(1-e_**2)))
# 1. profile over k at the APOGEE speed
rows = []
for kf in (0.2319, 0.24, 0.25, 0.26, 0.27, 0.28, 0.30):
    x, c = best(jf(D, lambda p, i, t: m_behind(t, p[2+i], kf, p[0], VA, p[1])), [0.82, 1.8e-3]+t0s, [0, 1e-5]+tlo, [1.9, 0.5]+thi, n=4)
    rows.append(dict(k=kf, b=round(x[0], 3), hidden_depth_ppm=round(1e6*x[1]), chi2=round(c, 1), b_plus_k=round(x[0]+kf, 3), max_hidden_frac=round(float(hidden_frac(np.array([x[0]]), kf)[0]), 3), b_front=round(RHO*x[0], 3), one_plus_k=round(1+kf, 3), margin=round(RHO*x[0]-1-kf, 3)))
PK_ = pd.DataFrame(rows); PK_['dchi2'] = (PK_.chi2-PK_.chi2.min()).round(1); print('\nCompanion behind at the APOGEE speed, k fixed on a grid:'); print(PK_.to_string(index=False))
# 2. the speed-free solution at the other conjunction
xs = FA['behind, speed free'][0]; ks, bs, vs = xs[0], xs[1], xs[2]
bf = RHO*bs; dep = float(blocked_frac(np.array([bf]), ks)[0]); dur = 24*2*np.sqrt(max((1+ks)**2-bf**2, 0))/(vs/RHO)
print('\nSpeed-free solution (k %.3f, b %.3f, %.2f x APOGEE speed): at the other conjunction b %.3f against 1 + k = %.3f -> eclipse of %.0f ppm lasting %.1f h' % (ks, bs, vs/VA, bf, 1+ks, 1e6*dep, dur))
# 3. chi2 against speed, with and without the condition "no graze at the other conjunction" (b >= (1 + k)/RHO)
rows = []
for f in (0.90, 0.95, 1.00, 1.05, 1.10, 1.15, 1.20, 1.25, 1.30):
    v = f*VA
    xu, cu = best(jf(D, lambda p, i, t: m_behind(t, p[3+i], p[0], p[1], v, p[2])), [0.25, 0.75, 1.7e-3]+t0s, [0.2319, 0, 1e-5]+tlo, [0.9, 1.9, 0.5]+thi, n=5)
    xc, cc = best(jf(D, lambda p, i, t: m_behind(t, p[3+i], p[0], (1+p[0])/RHO+p[1], v, p[2])), [0.2319*1.01, 0.03, 1.8e-3]+t0s, [0.2319, 0, 1e-5]+tlo, [0.9, 1.0, 0.5]+thi, n=5)
    rows.append(dict(speed_over_apogee=f, a_over_R1=round(155.41*f, 1), R1_if_orbit_fixed=round(1.70/f, 2), chi2_free=round(cu, 1), k_free=round(xu[0], 3), b_free=round(xu[1], 3), graze_other_conj_ppm=round(1e6*float(blocked_frac(np.array([RHO*xu[1]]), xu[0])[0])),
                     chi2_no_graze=round(cc, 1), k_ng=round(xc[0], 3), b_ng=round((1+xc[0])/RHO+xc[1], 3), fp_ng_ppm=round(1e6*xc[2])))
PV = pd.DataFrame(rows); print('\nCompanion behind, k >= 0.2319, against crossing speed:'); print(PV.to_string(index=False))
print('took %.0f s' % (time.time()-tic))


# ==============================================================================================================
# Part 3: the other conjunction, 59.4 to 59.7 d after each dip (cell 22 part A, then cell 24 with the sign corrected)
# ==============================================================================================================
print('\n===== Part 3: the other conjunction, 59.4 to 59.7 d after each dip (cell 22 part A, then cell 24 with the sign corrected) =====')
# A. KOI-2677: the companion-in-front conjunction, 59.4 d (session) to 59.7 d (earlier review) after each dip
def stack(offset, T14, f, hw=2.0, order=2):
    num = den = 0.0; nwin = 0
    for tc0 in EV:
        tc = tc0 + offset; got = window(tc, hw)
        if got is None: continue
        t, y, _ = got
        if len(t) < 0.6*2*hw/CAD or (np.abs(t-tc) < T14/2).sum() < 0.6*T14/CAD: continue
        tpl = trap(t, tc, 1.0, T14, f) - 1; X = np.column_stack([design(t, tc, order), tpl]); c = np.linalg.lstsq(X, y, rcond=None)[0]; r = y - X@c
        sg = 1.4826*np.median(np.abs(r-np.median(r))); var = np.linalg.inv(X.T@X)[-1, -1]*sg*sg
        num += -c[-1]/var; den += 1/var; nwin += 1      # depth positive for a dip
    return (num/den, 1/np.sqrt(den), nwin) if den > 0 else (np.nan, np.nan, 0)
for nm, T14, f in (('V-shaped graze, 7 h', 7/24, 0.5), ('box, 0.4 d', 0.4, 0.02), ('dip shape stretched by 1.6 (16.4 h)', 16.4/24, 0.335)):
    offs = np.arange(57.0, 62.01, 0.05); S = np.array([stack(o, T14, f) for o in offs]); snr = S[:, 0]/S[:, 1]; j = np.nanargmax(snr)
    print('other conjunction, %s: %d windows; stacked 3-sigma limit %.0f ppm (median over 57-62 d after the dips); most dip-like: %.0f +- %.0f ppm at +%.2f d (%.1f sigma); most negative %.1f sigma' % (nm, int(np.nanmax(S[:, 2])), 3e6*np.nanmedian(S[:, 1]), 1e6*S[j, 0], 1e6*S[j, 1], offs[j], snr[j], np.nanmin(snr)))
# sanity: the same stack at the dips themselves
print('same stack at the dips (dip shape, 10.27 h): depth %.0f +- %.0f ppm' % tuple(1e6*np.array(stack(0.0, 10.27/24, 0.335)[:2])))

def stack2(offset, T14, f, hw=2.0, order=2):
    d_, e__, n_ = stack(offset, T14, f, hw, order); return -d_, e__, n_      # stack() returned minus the dip depth; here a dip is positive
print('check at the dips (dip shape, 10.27 h): depth %.0f +- %.0f ppm' % tuple(1e6*np.array(stack2(0.0, 10.27/24, 0.335)[:2])))
rows = []
for nm, T14, f in (('V-shaped graze, 7 h', 7/24, 0.5), ('box, 0.4 d', 0.4, 0.02), ('dip shape stretched by 1.6 (16.4 h)', 16.4/24, 0.335)):
    offs = np.arange(57.0, 62.01, 0.05); S = np.array([stack2(o, T14, f) for o in offs]); snr = S[:, 0]/S[:, 1]; j = np.nanargmax(snr)
    i0 = np.argmin(np.abs(offs-59.4)); i1 = np.argmin(np.abs(offs-59.7))
    print('%s: %d windows; 3-sigma limit %.0f ppm; at +59.4 d: %.0f +- %.0f ppm; at +59.7 d: %.0f +- %.0f ppm; most dip-like in 57-62 d: %.0f +- %.0f ppm at +%.2f d (%.1f sigma)' % (nm, int(np.nanmax(S[:, 2])), 3e6*np.nanmedian(S[:, 1]), 1e6*S[i0, 0], 1e6*S[i0, 1], 1e6*S[i1, 0], 1e6*S[i1, 1], 1e6*S[j, 0], 1e6*S[j, 1], offs[j], snr[j]))
    rows.append((nm, offs[j]))
# per-window depths at the most dip-like offset of the box template: does it repeat?
o = rows[1][1]
for tc0 in EV:
    tc = tc0+o; got = window(tc, 2.0)
    if got is None or len(got[0]) < 100: print('  window at %.2f: no usable data' % tc); continue
    t, y, q = got; tpl = trap(t, tc, 1.0, 0.4, 0.02)-1; X = np.column_stack([design(t, tc, 2), tpl]); c = np.linalg.lstsq(X, y, rcond=None)[0]; r = y-X@c; sg = 1.4826*np.median(np.abs(r-np.median(r)))
    print('  window at %.2f (Q%d): %.0f +- %.0f ppm' % (tc, q, -1e6*c[-1], 1e6*np.sqrt(np.linalg.inv(X.T@X)[-1, -1])*sg))


# ==============================================================================================================
# Part 4: own fit of the APOGEE velocities (cell 26)
# ==============================================================================================================
print('\n===== Part 4: own fit of the APOGEE velocities (cell 26) =====')
rv = pd.read_csv(f'{R}/tier3_rv.csv')
def kepM(nu, e):
    E = 2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2), np.sqrt(1+e)*np.cos(nu/2)); return E - e*np.sin(E)
ap = rv[(rv.kic==9958387)].sort_values('jd'); print(ap.catalogue.value_counts().to_dict(), 'span %.0f d' % (ap.jd.max()-ap.jd.min()))
ta, va, sa = ap.jd.values-2454833.0, ap.rv_kms.values, ap.rv_err_kms.values
def solveE(M, e):
    E = M.copy()
    for _ in range(80): E = E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def rvmod(p, t):
    P, tp, ecw, esw, K, gam = p; e = np.hypot(ecw, esw); w = np.arctan2(esw, ecw)
    E = solveE(2*np.pi*((t-tp)/P % 1), e); nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
    return gam + K*(np.cos(nu+w)+e*np.cos(w))
bestr = None
for tp0 in np.linspace(0, 237.7, 25):
    for w0 in np.radians([0, 90, 180, 270, 330]):
        try:
            r = least_squares(lambda p: (rvmod(p, ta)-va)/sa, [237.72, 1000+tp0, 0.45*np.cos(w0), 0.45*np.sin(w0), 10.5, 7.1], x_scale=[1, 10, .1, .1, 1, 1])
        except Exception: continue
        if bestr is None or r.cost < bestr.cost: bestr = r
p = bestr.x; e = np.hypot(p[2], p[3]); w = np.degrees(np.arctan2(p[3], p[2])) % 360; K = p[4]
if K < 0: K, w = -K, (w+180) % 360
res = rvmod(p, ta)-va; chi = 2*bestr.cost; dof = len(ta)-6; rms = res.std()
print('own fit: P %.3f d, e %.4f, omega %.2f deg, K1 %.3f km/s, gamma %.3f; chi2 %.1f for %d dof; rms %.3f km/s' % (p[0], e, w, K, p[5], chi, dof, rms))
cov = np.linalg.inv(bestr.jac.T@bestr.jac)*max(1.0, chi/dof)
dr = np.random.default_rng(5).multivariate_normal(p, cov, 20000)
def conj_times(pp, near):
    P, tp, ecw, esw, K_, g_ = pp; e = np.hypot(ecw, esw); w = np.arctan2(esw, ecw)
    if K_ < 0: w = w+np.pi
    out = []
    for th in (3*np.pi/2, np.pi/2):       # companion behind, companion in front
        t = tp + kepM(th-w, e)/(2*np.pi)*P; out.append(t)
    return out, P, e, w
dB, dF, gap, sf = [], [], [], []
for pp in dr:
    (tb_, tf_), P_, e2, w2 = conj_times(pp, None)
    kcyc = np.round((EV[3]-tb_)/P_); tb_ = tb_+kcyc*P_          # behind conjunction nearest the fourth dip (BKJD 910.33)
    g = (tf_-conj_times(pp, None)[0][0]) % P_; dB.append(tb_-EV[3]); gap.append(g); dF.append(tb_+g-EV[3]); sf.append((1-e2*np.sin(w2))/np.sqrt(1-e2**2))
dB, dF, gap, sf = map(np.array, (dB, dF, gap, sf)); q = lambda a: tuple(np.percentile(a, [50, 16, 84]))
print('companion-behind conjunction minus the dip at BKJD 910.33: %+.2f d (16-84%%: %+.2f to %+.2f)' % q(dB))
print('behind -> in front interval: %.2f d (%.2f to %.2f)' % q(gap))
print('companion-in-front conjunction, days after the dip, from the velocities alone: %.2f (%.2f to %.2f)' % q(dF))
print('speed at the dips over circular: %.4f (%.4f to %.4f)' % q(sf))


# ==============================================================================================================
# Part 5: chi-squared against crossing speed, and the APOGEE fit with the period fixed at Kepler's (paper_figures.ipynb)
# ==============================================================================================================
print('\n===== Part 5: chi-squared against crossing speed, and the APOGEE fit with the period fixed at Kepler\'s (paper_figures.ipynb) =====')
import glob, os, json, time, pickle
import numpy as np, pandas as pd
from astropy.io import fits
from scipy.optimize import least_squares
tic = time.time()
KIC = '9958387'; PK = 237.787237; T0B = 2455029.971 - 2454833.0; EV = [T0B + n*PK for n in range(6)]
CAD = 0.0204340; NS = 11; SUB = ((np.arange(NS)+0.5)/NS - 0.5)*CAD
LC = []
for fn in sorted(glob.glob(f'{R}/lightcurves/{KIC}/kplr*_llc.fits')):
    with fits.open(fn) as h:
        d = h[1].data; LC.append(dict(q=h[0].header['QUARTER'], t=np.asarray(d['TIME'], float), pdc=np.asarray(d['PDCSAP_FLUX'], float), qual=np.asarray(d['SAP_QUALITY'], int)))
def window(tc, hw):
    for l in LC:
        t = l['t']
        if np.nanmin(t) < tc < np.nanmax(t):
            ok = np.isfinite(t) & np.isfinite(l['pdc']) & ((l['qual'] & (1|2|4|8|32|128|256)) == 0) & (np.abs(t-tc) < hw); return t[ok], l['pdc'][ok]/np.nanmedian(l['pdc'][ok]), l['q']
def design(t, tc, order=2): return np.stack([(t-tc)**j for j in range(order+1)], 1)
D = []
for tc in EV:
    t, y, q = window(tc, 1.5); X = design(t, tc); oot = np.abs(t-tc) > 0.42; r = y[oot] - X[oot] @ np.linalg.lstsq(X[oot], y[oot], rcond=None)[0]
    D.append(dict(tc=tc, t=t, y=y, X=X, sig=1.4826*np.median(np.abs(r-np.median(r))), q=q))
def resid(y, X, shape, sig): A = X*shape[:, None]; return (y - A @ np.linalg.lstsq(A, y, rcond=None)[0])/sig
def trap(t, t0, dep, T14, f): x = np.abs(t[:, None]+SUB[None, :]-t0); return 1 - np.clip((T14/2-x)/max(f*T14, 1e-9), 0, 1).mean(1)*dep
U1, U2 = 0.32, 0.30; _x, _w = np.polynomial.legendre.leggauss(48)
def hidden_frac(s, k):
    s = np.asarray(s, float); out = np.zeros_like(s); full = s <= 1-k; part = (s < 1+k) & ~full; out[full] = 1.0; sp = s[part]
    A = k*k*np.arccos(np.clip((sp*sp+k*k-1)/(2*sp*k), -1, 1)) + np.arccos(np.clip((sp*sp+1-k*k)/(2*sp), -1, 1)) - 0.5*np.sqrt(np.clip((-sp+k+1)*(sp+k-1)*(sp-k+1)*(sp+k+1), 0, None))
    out[part] = A/(np.pi*k*k); return out
def blocked_frac(s, k, u1=U1, u2=U2):
    s = np.asarray(s, float); out = np.zeros_like(s); on = s < 1+k
    sp = s[on]; lo = np.clip(sp-k, 0, 1); hi = np.minimum(1.0, sp+k); c = (lo+hi)/2; h = (hi-lo)/2
    phi = (np.pi/2)*_x[None, :]; r = c[:, None]+h[:, None]*np.sin(phi); jac = h[:, None]*np.cos(phi)*(np.pi/2)*_w[None, :]
    mu = np.sqrt(np.clip(1-r*r, 0, 1)); I = 1-u1*(1-mu)-u2*(1-mu)**2
    with np.errstate(divide='ignore', invalid='ignore'): ca = (r*r+sp[:, None]**2-k*k)/(2*r*sp[:, None])
    al = np.where(r <= k-sp[:, None], np.pi, np.arccos(np.clip(np.nan_to_num(ca, nan=1.0, posinf=1.0, neginf=-1.0), -1, 1)))
    out[on] = (I*2*r*al*jac).sum(1)/(np.pi*(1-u1/3-u2/6)); return out
def sep(t, t0, b, v): return np.sqrt(b*b + (v*(t[:, None]+SUB[None, :]-t0))**2)
def m_behind(t, t0, k, b, v, fp): s = sep(t, t0, b, v); return 1 - fp*hidden_frac(s.ravel(), k).reshape(s.shape).mean(1)
def m_front(t, t0, k, b, v): s = sep(t, t0, b, v); return 1 - blocked_frac(s.ravel(), k).reshape(s.shape).mean(1)
def best(fun, x0, lo, hi, n=6, seed=3):
    rg = np.random.default_rng(seed); bb = None; lo = np.array(lo, float); hi = np.array(hi, float)
    for i in range(n):
        x = np.array(x0, float) if i == 0 else lo + (hi-lo)*rg.uniform(size=len(lo))
        if i > 0: x[-6:] = x0[-6:]
        r = least_squares(fun, np.clip(x, lo+1e-9, hi-1e-9), bounds=(lo, hi), x_scale='jac')
        if bb is None or r.cost < bb.cost: bb = r
    return bb.x, 2*bb.cost
def jf(sf): return lambda p: np.concatenate([resid(e['y'], e['X'], sf(p, i, e['t']), e['sig']) for i, e in enumerate(D)])
KMIN = 0.2319; RHO = 1.6017; VA = 2*np.pi/PK*155.41
t0s = list(EV); tlo = [x-0.15 for x in EV]; thi = [x+0.15 for x in EV]
xt, ct = best(jf(lambda p, i, t: trap(t, p[3+i], p[0], p[1], p[2])), [1.6e-3, 0.43, 0.33]+t0s, [1e-5, 0.1, 0.001]+tlo, [1e-2, 1.2, 0.5]+thi, n=8)
def f_behind(v, n=6): return best(jf(lambda p, i, t: m_behind(t, p[3+i], p[0], p[1], v, p[2])), [KMIN*1.02, 0.8, 1.8e-3]+t0s, [KMIN, 0, 1e-5]+tlo, [0.9, 1.9, 0.5]+thi, n=n)
def f_behind_ng(v, n=6): return best(jf(lambda p, i, t: m_behind(t, p[3+i], p[0], (1+p[0])/RHO+p[1], v, p[2])), [KMIN*1.01, 0.03, 1.8e-3]+t0s, [KMIN, 0, 1e-5]+tlo, [0.9, 1.0, 0.5]+thi, n=n)
def f_front(v, kmin=KMIN, kmax=0.9, n=8): return best(jf(lambda p, i, t: m_front(t, p[2+i], p[0], p[1], v)), [max(kmin*1.02, 0.03), 1.1 if kmin > 0.1 else 0.7]+t0s, [kmin, 0]+tlo, [kmax, 1.9 if kmin > 0.1 else 1.2]+thi, n=n)
xb, cb = f_behind(VA, 8); xf, cf = f_front(VA, n=12); xs, cs = f_front(VA, 0.005, 0.1, 8)
print('n %d; chi2 at the APOGEE speed (%.3f R1/d): free trapezoid %.1f, behind %.1f (k %.3f b %.3f fp %.0f ppm), front companion %.1f (k %.3f b %.3f), small body %.1f (k %.4f b %.3f)' % (sum(len(e['t']) for e in D), VA, ct, cb, xb[0], xb[1], 1e6*xb[2], cf, xf[0], xf[1], cs, xs[0], xs[1]))
VG = np.array([0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 3.9, VA, 4.3, 4.6, 5.0, 6.0, 8.0]); rows = []
for v in VG:
    b1 = f_behind(v, 5); b2 = f_behind_ng(v, 5); f1 = f_front(v, n=7); rows.append(dict(v=v, behind=b1[1], behind_ng=b2[1], front=f1[1], k_front=f1[0][0], b_front=f1[0][1]))
SC = pd.DataFrame(rows); SC['d_behind'] = SC.behind-ct; SC['d_behind_ng'] = SC.behind_ng-ct; SC['d_front'] = SC.front-ct; print(SC.round(3).to_string(index=False))
# APOGEE velocities: Keplerian fit with the period fixed at Kepler's; phase 0 = a Kepler dip
rv = pd.read_csv(f'{R}/tier3_rv.csv'); ap = rv[rv.kic == 9958387].sort_values('jd'); ta, va, sa = ap.jd.values-2454833.0, ap.rv_kms.values, ap.rv_err_kms.values
def solveE(M, e):
    E = M.copy()
    for _ in range(80): E = E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def rvmod(p, t):
    tp, ecw, esw, K, gam = p; e = np.hypot(ecw, esw); w = np.arctan2(esw, ecw); E = solveE(2*np.pi*(((t-tp)/PK) % 1), e); nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2)); return gam + K*(np.cos(nu+w)+e*np.cos(w))
bestr = None
for tp0 in np.linspace(0, PK, 25):
    for w0 in np.radians([0, 90, 180, 270, 330]):
        r = least_squares(lambda p: (rvmod(p, ta)-va)/sa, [1000+tp0, 0.45*np.cos(w0), 0.45*np.sin(w0), 10.5, 7.1], x_scale=[10, .1, .1, 1, 1])
        if bestr is None or r.cost < bestr.cost: bestr = r
p = bestr.x; ee = np.hypot(p[1], p[2]); ww = np.arctan2(p[2], p[1]); 
def kepM(nu, e): E = 2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2), np.sqrt(1+e)*np.cos(nu/2)); return E - e*np.sin(E)
tb = (p[0] + kepM(3*np.pi/2-ww, ee)/(2*np.pi)*PK - T0B) % PK; tfr = (p[0] + kepM(np.pi/2-ww, ee)/(2*np.pi)*PK - T0B) % PK; tb = tb-PK if tb > PK/2 else tb
print('APOGEE fit, period fixed at %.3f d: e %.4f, omega %.2f deg, K1 %.3f km/s, gamma %.3f, rms %.3f km/s; companion behind %+.2f d from the dips, in front %.2f d after them' % (PK, ee, np.degrees(ww) % 360, p[3], p[4], (rvmod(p, ta)-va).std(), tb, tfr))
print('took %.0f s' % (time.time()-tic))
