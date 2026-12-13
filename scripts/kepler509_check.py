"""Kepler-509 (KOI-276, KIC 11133306): the check behind the Limits section of the Research Note "Two Kepler planet candidates
that Gaia DR4 shows to be binary stars" (Douglas Chini). Claude wrote this code.

Gaia DR4 lists a 2.44-day spectroscopic orbit for this star, the host of the confirmed 41.75-day planet Kepler-509 b. The check:
how significant is Gaia's velocity amplitude, how much Doppler beaming would that orbit put in the Kepler light curve, and how
much does Kepler show at that period.

usage: python3 -I scripts/kepler509_check.py <folder>      (prints only)
Reads <folder>/kepler509/gaia_rows_*.csv. The rows that need the Kepler light curve are computed only if its files are in
<folder>/cache/tier3/lightcurves/11133306/ (where scripts/tier3_lc_get.sh 11133306 puts them) or <folder>/lightcurves/11133306/.
The last row also needs NASA's cumulative KOI table in <folder>/cache/archive_filter/nea_cumulative_koi.csv.
The numbers of the original run are in kepler509/checks.csv.

Where it comes from. The code is the Kepler-509 part of scripts/sb1_followup.py in the private working repository (commit
48522e0; lines 89-102, 111, 125, 154-156 and 197-238). That script also covers other stars and is not released. Changes made for
this file, and no others:
  - Gaia's rows are read from kepler509/gaia_rows_*.csv, which hold this star's rows of the tables the original fetched;
  - the light curve is loaded after the rows that do not need it, and the light-curve rows are skipped if it is absent;
  - the box search is skipped if the cumulative KOI table is absent;
  - the rows are printed instead of being written to a table shared with other stars."""
import sys, os, glob, numpy as np, pandas as pd
ROOT = os.path.abspath(sys.argv[1]); sys.path.insert(0, os.path.join(ROOT, 'scripts'))
import kepler_lc as K
STARS = {'K00276.01': (11133306, '2129495057954829952', 'Kepler-509')}
G = {t: pd.read_csv(os.path.join(ROOT, 'kepler509', f'gaia_rows_{t}.csv'), dtype={'source_id': str}) for t in ('nss_two_body_orbit', 'nss_masses', 'gaia_source')}
LC = next((d for d in (os.path.join(ROOT, 'cache', 'tier3', 'lightcurves'), os.path.join(ROOT, 'lightcurves')) if glob.glob(os.path.join(d, '11133306', 'kplr*_llc.fits'))), None)
_koi = os.path.join(ROOT, 'cache', 'archive_filter', 'nea_cumulative_koi.csv')
koi = pd.read_csv(_koi).set_index('kepoi_name') if os.path.exists(_koi) else None

def lc(kic):
    t, f, q, rb = K.load(LC, kic); return t, K.flatten(t, f, win=10.0), q

def harm(t, y, freqs):
    A = [np.ones_like(t)] + [g(2*np.pi*fr*t) for fr in freqs for g in (np.cos, np.sin)]
    A = np.stack(A, 1); c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return [float(np.hypot(c[1 + 2*i], c[2 + 2*i])) for i in range(len(freqs))], [float(np.degrees(np.arctan2(-c[2 + 2*i], c[1 + 2*i])) % 360) for i in range(len(freqs))]

def ctrl(t, y, avoid, n=200, seed=3):
    r = np.random.default_rng(seed); out = []
    while len(out) < n:
        fr = r.uniform(0.2, 3.0)
        if min(abs(fr - a) for a in avoid) > 0.02: out.append(harm(t, y, [fr])[0][0])
    return float(np.median(out)), float(np.percentile(out, 99))

fr = np.arange(0.05, 5.0, 2e-5); from astropy.timeseries import LombScargle
def beam_factor(Teff):
    """Doppler beaming factor 3 - alpha = x e^x/(e^x - 1) for a black body at 0.6 micron (Loeb & Gaudi 2003; as tier3_koi4024_phase.py)"""
    x_ = 6.626e-27*2.998e10/(6.0e-5*1.381e-16*Teff); return x_*np.exp(x_)/(np.exp(x_) - 1)

rows = []
def add(koi_, test, value, **kw): rows.append(dict(koi=koi_, test=test, value=value, **kw))

# Kepler-509
name = 'K00276.01'; o = G['nss_two_body_orbit'][G['nss_two_body_orbit'].source_id == STARS[name][1]].iloc[0]
ms = G['nss_masses'][G['nss_masses'].source_id == STARS[name][1]].iloc[0]
add(name, 'K1 / error', round(o.semi_amplitude_primary/o.semi_amplitude_primary_error, 2),
    note=f'K1 {o.semi_amplitude_primary:.2f} +- {o.semi_amplitude_primary_error:.2f} km/s; P {o.period:.5f} +- {o.period_error:.5f} d; e {o.eccentricity:.2f} +- {o.eccentricity_error:.2f}; '
         f'significance {o.significance:.2f}; gof {o.gof:.2f}; bootstrap_probability {o.bootstrap_probability}; conf_spectro_period {o.conf_spectro_period}; '
         f'f_statistics {o.f_statistics}; rv_n_good_obs_primary {o.rv_n_good_obs_primary}; flags {o["flags"]}; m2 >= {ms.m2_lower:.4f} Msun (M1 {ms.m1:.2f})')

# Kepler-509 light curve at the SB1 period: starspots at 2.44 d would make an RV signal suspect; a transiting companion would show
kic = 11133306; Pg = float(o.period); fg = 1/Pg
gs = G['gaia_source'][G['gaia_source'].source_id == STARS[name][1]].iloc[0]; Bf = beam_factor(float(gs.teff))
add(name, 'expected Doppler beaming at f_Gaia from K1', round(1e6*Bf*float(o.semi_amplitude_primary)/2.998e5, 1), unit='ppm',
    note=f'B = {Bf:.2f} (black body, Teff {gs.teff:.0f}); independent of inclination; 1-sigma range of K1: '
         f'{1e6*Bf*(o.semi_amplitude_primary - o.semi_amplitude_primary_error)/2.998e5:.0f}-{1e6*Bf*(o.semi_amplitude_primary + o.semi_amplitude_primary_error)/2.998e5:.0f} ppm')
def rv_harmonics(e, w_deg):
    """semi-amplitudes of the first two Fourier terms of an eccentric RV curve, per unit K"""
    M = np.linspace(0, 2*np.pi, 20000, endpoint=False); E = M.copy()
    for _ in range(80): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    nu = 2*np.arctan2(np.sqrt(1 + e)*np.sin(E/2), np.sqrt(1 - e)*np.cos(E/2)); c = np.fft.rfft(np.cos(nu + np.radians(w_deg)) + e*np.cos(np.radians(w_deg)))/len(M)*2
    return float(abs(c[1])), float(abs(c[2]))
h1, h2 = rv_harmonics(float(o.eccentricity), float(o.arg_periastron)); bexp = 1e6*Bf*float(o.semi_amplitude_primary)/2.998e5
add(name, 'expected beaming on the eccentric orbit: at f_Gaia, at 2 f_Gaia', f'{h1*bexp:.1f}; {h2*bexp:.1f}', unit='ppm',
    note=f'Fourier terms of the RV curve with e {o.eccentricity:.2f}, omega {o.arg_periastron:.1f}: {h1:.3f} and {h2:.3f} of K1; with K1 - 1 sigma: {h1*bexp*(1 - o.semi_amplitude_primary_error/o.semi_amplitude_primary):.1f} ppm at f_Gaia')
if LC is None:
    print('no light curve of KIC 11133306 in this folder: the light-curve rows are skipped')
else:
    t, y, q = lc(kic)
    # injection: a sinusoid of that amplitude added to the raw light curve before flattening, then measured the same way
    t_r, f_r, q_r, _ = K.load(LC, kic); inj = 1e-6*bexp*np.cos(2*np.pi*fg*t_r)
    add(name, 'injection check: the expected beaming added before flattening, recovered', round(1e6*harm(t_r, K.flatten(t_r, f_r*(1 + inj), win=10.0), [fg])[0][0], 1), unit='ppm')
    amps, phs = harm(t, y, [fg, 2*fg]); med, p99 = ctrl(t, y, [fg, 2*fg, 3*fg])
    add(name, 'Kepler: semi-amplitudes at f_Gaia, 2 f_Gaia (2.438, 1.219 d)', '; '.join(f'{1e6*a:.1f}' for a in amps), unit='ppm',
        control_median_ppm=round(1e6*med, 1), control_99pct_ppm=round(1e6*p99, 1))
    pr = LombScargle(t, y).power(fr); top = []
    for j in np.argsort(pr)[::-1]:
        if all(abs(fr[j] - x) > 0.01 for x in top): top.append(fr[j])
        if len(top) == 5: break
    add(name, 'Kepler: strongest periodogram peaks (period d)', '; '.join(f'{1/x:.4f}' for x in top), note='running median +-5 d removes longer rotation periods')
    if koi is None:
        print('no cumulative KOI table in this folder: the box search is skipped')
    else:
        kk = koi.loc[name]; own = np.abs(((t - float(kk.koi_time0bk) + float(kk.koi_period)/2) % float(kk.koi_period)) - float(kk.koi_period)/2) < 0.2
        best = (0, 0, 0)
        for t0 in np.arange(0, Pg, 0.005):   # box search at the SB1 period, transits of Kepler-509 b masked
            ph = ((t[~own] - t0)/Pg + 0.5) % 1 - 0.5; inn = np.abs(ph) < 0.04/Pg      # 2-h box
            if inn.sum() < 50: continue
            d_ = -y[~own][inn].mean(); e_ = y[~own][~inn].std()/np.sqrt(inn.sum())
            if d_/e_ > best[0]: best = (d_/e_, d_, t0)
        add(name, 'Kepler: deepest 2-h box at the SB1 period (b transits masked)', f'{1e6*best[1]:.1f} ppm at {best[0]:.1f} sigma', note='over 0.005-d steps of epoch; a 1 RJup body on a 1.1 Rsun star gives about 8,000 ppm')
for r_ in rows: print(' | '.join(f'{k}: {v}' for k, v in r_.items()))
