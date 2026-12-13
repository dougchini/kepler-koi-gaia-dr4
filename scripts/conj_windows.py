"""Every conjunction that a star's Gaia DR4 orbit predicts inside Kepler's time span, whether Kepler has data there, and whether a
dip is seen.   usage: python3 -I conj_windows.py <project_dir> KIC [KIC ...]     -> conj_windows.csv, dips_found.csv
Nothing is fetched here (Gaia tables through results.py; light curves saved by lc_get.sh; orbit_geometry.csv for the conjunction roles).

Two kinds of prediction, both listed:
  'Gaia alone'      conjunction times from the Gaia elements (period, periastron time, e, omega), carried back to the Kepler years;
                    errors from 20000 draws of the elements treated as independent Gaussians.
  'from the event'  assumes the Kepler event IS the conjunction of the Gaia orbit nearest to it (A or B, see orbit_geometry.py).
                    The same conjunction then recurs every period, and the other conjunction falls a fixed interval away that depends
                    only on e and omega.  The period is Kepler's where Kepler measured one that Gaia agrees with, else Gaia's.
Window = prediction +- 2 sigma (at least +- 1 day).  coverage = share of the window's 29.4-minute cadences with usable data.
Dips: flux flattened with a 4-day running median; mean flux in sliding boxes of 0.2, 0.4 and 0.8 days; noise for each box length
from the scatter of all box means of that star (so stellar variability counts as noise).  A dip is reported at 6 sigma or more;
otherwise the label gives that 6-sigma depth for a 0.4-day box (the search threshold) and the 3-sigma noise level.  Windows with no data say so.
A dip is flagged 'beside a data gap' when a gap of more than half a day (quarter boundary, monthly downlink, safe mode) ends less than
2 days before it or starts less than 1 day after it: flux ramps after such gaps are a known instrumental effect.  A dip whose cadences
mostly carry rolling-band flags is flagged as a likely artifact too."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import results as R, kepler_lc as K
OUT = sys.argv[1]; KICS = [int(x) for x in sys.argv[2:]]; LC = OUT + '/lightcurves'
T_START, T_END = 120.5, 1591.0      # Kepler long-cadence data, BKJD (Q0 start to Q17 end)
BOXES = (0.2, 0.4, 0.8); SNR_MIN = 6.0; N = 20000
geo = pd.read_csv(OUT + '/orbit_geometry.csv').set_index('kic')

def draws(o, seed=1):
    r = np.random.default_rng(seed); gs = lambda v, e: r.normal(v, e if np.isfinite(e) else 0.0, N)
    P = gs(o.period, o.period_error); tp = R.REF_BKJD + gs(o.t_periastron, o.t_periastron_error)
    e = np.clip(gs(o.eccentricity, o.eccentricity_error), 0, 0.97); w = np.radians(gs(o.arg_periastron, o.arg_periastron_error)); tc = {}
    for lab, nu0 in (('A', np.pi/2), ('B', 3*np.pi/2)):
        nu = nu0 - w; E = 2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2), np.sqrt(1+e)*np.cos(nu/2)); tc[lab] = tp + (E - e*np.sin(E))/(2*np.pi)*P
    return P, tc
ms = lambda x: (float(np.median(x)), float(0.5*(np.percentile(x, 84) - np.percentile(x, 16))))

class Curve:
    def __init__(self, kic):
        self.t, self.f, self.q, self.rb = K.load(LC, kic); self.r = K.flatten(self.t, self.f, 4.0)
        g = np.flatnonzero(np.diff(self.t) > 0.5); self.gap_end = np.concatenate([[self.t[0]], self.t[g + 1]]); self.gap_start = np.concatenate([self.t[g], [self.t[-1]]])
        cs = np.concatenate([[0.0], np.cumsum(self.r)]); self.box = {}
        for D in BOXES:
            lo = np.searchsorted(self.t, self.t - D/2); hi = np.searchsorted(self.t, self.t + D/2); n = hi - lo
            mean = np.where(n >= 0.6*D/K.CAD, (cs[hi] - cs[lo])/np.maximum(n, 1), np.nan); good = np.isfinite(mean)
            sig = 1.4826*np.median(np.abs(mean[good] - np.median(mean[good]))); self.box[D] = (mean, sig)
    def coverage(self, lo, hi):
        return float(((self.t >= lo) & (self.t <= hi)).sum() / max(1.0, (hi - lo)/K.CAD))
    def dips(self, lo, hi):
        """distinct dips at SNR_MIN or more with centre in [lo, hi]: list of dict(time, depth_ppm, width_h, snr, flag), strongest first"""
        m = (self.t >= lo) & (self.t <= hi); found = []
        if not m.any(): return found
        snr = np.nanmax(np.vstack([np.where(np.isfinite(self.box[D][0]), -self.box[D][0]/self.box[D][1], 0.0) for D in BOXES]), axis=0); idx = np.flatnonzero(m & (snr >= SNR_MIN))
        for i in idx[np.argsort(-snr[idx])]:
            if any(abs(self.t[i] - d['_t']) < 1.5 for d in found): continue
            mm = K.measure(self.t, self.f, self.t[i], search=0.5)
            if mm is None: continue
            frb = float(self.rb[np.abs(self.t - mm['tmin']) < mm['fwhm_d']/2].mean()) if (np.abs(self.t - mm['tmin']) < mm['fwhm_d']/2).any() else 0.0
            lo_, hi_ = mm['tmin'] - mm['fwhm_d']/2, mm['tmin'] + mm['fwhm_d']/2
            gap = bool(((self.gap_end > lo_ - 2.0) & (self.gap_end < hi_)).any() or ((self.gap_start > lo_) & (self.gap_start < hi_ + 1.0)).any())
            flag = '; '.join(['rolling-band flags: likely artifact'] * int(frb > 0.5) + ['beside a data gap: likely instrumental'] * int(gap))
            found.append(dict(_t=self.t[i], time=round(mm['tmin'], 2), depth_ppm=round(1e6*mm['depth']), width_h=round(24*mm['fwhm_d'], 1), snr=round(float(snr[i]), 1), flag=flag))
        return found
    def limit(self, nsig=3): return round(1e6*nsig*self.box[0.4][1])

def one_star(k):
    s = R.d[R.d.kic == k].iloc[0]; o_all = R.orb[R.orb.source_id == s.source_id]; g = geo.loc[k]
    o = o_all.loc[o_all.assign(has_i=o_all.inclination.notna())[['has_i', 'significance']].sort_values(['has_i', 'significance'], ascending=False).index[0]]
    assert abs(o.period - g.gaia_period_d) < 0.06, 'orbit_geometry.csv was made from another orbit row'
    P, tc = draws(o); cv = Curve(k); rows = []; role = {'A': g.role_A, 'B': g.role_B}
    def add(basis, lab, cyc, tt):
        tm, sg = ms(tt); half = max(2*sg, 1.0); lo, hi = tm - half, tm + half
        if hi < T_START or lo > T_END: return
        cov = cv.coverage(max(lo, T_START), min(hi, T_END)) if min(hi, T_END) > max(lo, T_START) else 0.0
        dd = cv.dips(lo, hi) if cov > 0 else []
        centre = bool((np.abs(cv.t - tm) < 0.5).any())
        if cov == 0: seen = 'no data in the window'
        elif dd: seen = '; '.join(f'dip at {d["time"]:.2f}: {d["depth_ppm"]} ppm, {d["width_h"]} h wide, {d["snr"]} sigma' + (f' ({d["flag"]})' if d['flag'] else '') for d in dd[:3])
        else: seen = f'no dip at {SNR_MIN:g} sigma or more ({cv.limit(SNR_MIN)} ppm for a 0.4-day dip; 3-sigma noise level {cv.limit()} ppm)'
        rows.append(dict(kic=k, prediction=basis, conjunction=lab, role=role[lab], cycle=int(cyc), predicted_bkjd=round(tm, 1), sigma_d=round(sg, 1), window_bkjd=f'{lo:.1f} to {hi:.1f}',
                         inside_kepler_span=bool(T_START <= tm <= T_END), kepler_coverage=round(cov, 2), data_at_prediction=centre, dip=seen))
    # ----- Gaia alone -----
    for lab in 'AB':
        k0 = int(np.round((np.median(tc[lab]) - 0.5*(T_START + T_END))/np.median(P)))
        for cyc in range(k0 - 6, k0 + 7): add('Gaia alone', lab, -cyc, tc[lab] - cyc*P)
    # ----- from the Kepler event -----
    near = g.conj_nearest; other = 'B' if near == 'A' else 'A'; t_ev = float(g.kepler_dip_bkjd)
    Pk = np.full(N, float(R.period_union(R.longt[R.longt.kic == k])[0][0][0])) if g.carried_with == 'Kepler period' else P
    dAB = np.mod(tc['B'] - tc['A'], P) * (np.median(Pk)/np.median(P)); step = dAB if near == 'A' else -dAB
    for n in range(-8, 9):
        add('from the event', near, n, t_ev + n*Pk + np.random.default_rng(2).normal(0, 1e-3, N))
        add('from the event', other, n, t_ev + step + n*Pk)
    w = pd.DataFrame(rows).sort_values(['prediction', 'predicted_bkjd']).reset_index(drop=True)
    alld = pd.DataFrame([dict(kic=k, **{a: b for a, b in d.items() if a != '_t'}) for d in cv.dips(T_START, T_END)])
    qs = sorted(set(int(x) for x in cv.q)); spans = [(float(cv.t[cv.q == x].min()), float(cv.t[cv.q == x].max())) for x in qs]
    print(f'# KIC {k}: Kepler quarters with data {qs}; usable cadences {len(cv.t)} = {len(cv.t)*K.CAD/(T_END - T_START)*100:.0f}% of the span; '
          f'event used {t_ev:.2f} = conjunction {near} ({role[near]}); A to next B {ms(np.mod(tc["B"] - tc["A"], P))[0]:.0f}+-{ms(np.mod(tc["B"] - tc["A"], P))[1]:.0f} d; period for "from the event": {g.carried_with}')
    print('#   data spans (BKJD): ' + ', '.join(f'{a:.0f}-{b:.0f}' for a, b in spans))
    return w, alld

if __name__ == '__main__':
    res = [one_star(k) for k in KICS]
    w = pd.concat([x[0] for x in res], ignore_index=True); dd = pd.concat([x[1] for x in res], ignore_index=True)
    w.to_csv(OUT + '/conj_windows.csv', index=False); dd.to_csv(OUT + '/dips_found.csv', index=False)
    print(w.to_csv(index=False), end=''); print('# every dip at 6 sigma or more in the whole light curve'); print(dd.to_csv(index=False), end='')
