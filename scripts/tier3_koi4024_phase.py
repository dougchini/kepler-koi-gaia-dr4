"""Bulk run, Tier 3 item c: KOI-4024.01 (KIC 10714072) out-of-dip light at Gaia's period and at half of it.

Gaia DR4 gives this star an SB1 orbit at P = 8.40604 d (K1 = 39.2 km/s, e = 0.13; nss_masses m2 >= 0.371 Msun) and an
OrbitalAlternative astrometric orbit at 8.4076 d (e = 0.717, i = 88.7 deg); Kepler's KOI-4024.01 dip repeats every 8.40693 d.
A companion of 0.37 Msun or more on that orbit makes the star's light vary at P and P/2 outside the dips:
  Doppler beaming      dF/F = -B v_r/c, v_r the primary's velocity; B = x e^x/(e^x - 1), x = hc/(lambda k Teff) at 0.6 micron
                       (a black body in the Kepler band; Teff 5159 K from Berger+ 2020 gives B = 4.4).  Needs only K1, so it holds
                       whatever the companion is.
  ellipsoidal          dF/F = -alpha_e q (R1/r)^3 sin^2 i cos 2theta, alpha_e = 0.15 (15+u)(1+tau)/(3-u), u = 0.6, tau = 0.4
                       (Morris & Naftilan 1993), r the separation at each time (eccentric orbit), theta = nu + omega - 90 deg
                       (theta = 0: companion in front, the conjunction where a dip made by the companion would be).
  reflection           dF/F = A_g (R2/r)^2 (1 - cos theta)/2 for a main-sequence companion (A_g = 0.5; R2 from the Mann+ 2015
                       relation, as tier2.py); left out for a white dwarf.
  The companion's own light dilutes all three by 1/(1 + L2/L1) (Mann+ 2015 absolute Kp, Gaia parallax, A_Kp = 0.859 A_V).
  sin i = 1 (a companion that makes the dip transits); m2 = 0.371 Msun, M1 = 0.811 Msun, R1 = 0.839 Rsun (Berger+ 2020).
Measured: PDCSAP and SAP flux (Kepler long cadence, quality as kepler_lc.py), dips masked (+-0.12 d about the KOI ephemeris),
one cubic per segment (segments split at gaps > 0.5 d, at least 3 d long) fitted jointly with cos/sin at P and P/2.
The star varies by about 0.6% rms; its strongest signal between 2 and 20 d (periodogram of one sinusoid on the same baseline)
is reported with its amplitude and phase quarter by quarter, and the fit is repeated with per-quarter sinusoids at that period
and half of it added to the baseline (spot modulation removed quarter by quarter; an orbital signal at another period survives).
Amplitudes are semi-amplitudes in ppm; phases in degrees of cos(2 pi (t - T0)/P - phase), T0 the Kepler dip epoch.  Errors: formal
(white noise scaled to the residual rms) and quarter jackknife (amplitude and phase); also the share of control periods with an
amplitude at least the measured one.  Model 'total' rows carry the spread of the predicted amplitude and phase over 200 draws of
Gaia's P, t_periastron, e, omega (and K1) within their errors.  The noise
floor from the star itself: the same fit at 400 trial periods between 5 and 14 d (none within 3% of P, P/2 or 2P), giving the
95th and 99th percentiles of the amplitude at the trial period and at half of it.  The model is projected onto the same design
(model time series in place of the flux, same segments), so a model amplitude is what the fit would return if the model were there.
Gaia's periastron time carried back to Kepler: SB1 period error 0.0027 d over ~370 cycles moves the model phase by about 0.1
cycle, so phases are given but the test is on amplitude.  PDC can weaken slow signals; the SAP fit is the check on that.
usage: python3 -I scripts/tier3_koi4024_phase.py <repo_root>   -> tier3_koi4024_phase.csv
Reads cache/tier3/lightcurves/10714072/, tier2_gaia_rows/nss_two_body_orbit.csv, cache/tier3/phase4024/berger20_10714072.tsv,
other_queries/viz_mann15_stars.tsv, cache/archive_filter/nea_cumulative_koi.csv."""
import sys, os, glob, numpy as np, pandas as pd
from astropy.io import fits
ROOT = os.path.abspath(sys.argv[1]); sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from kepler_lc import DROP
KIC, SID = 10714072, '2131643641112197888'
LC = os.path.join(ROOT, 'cache', 'tier3', 'lightcurves')
REF_BKJD = 2457936.875 - 2454833.0
G, MSUN, RSUN, C_KMS = 6.674e-11, 1.989e30, 6.957e8, 299792.458
M1, R1, M2 = 0.811, 0.839, 0.371
U_LD, TAU, A_G = 0.6, 0.4, 0.5

def vizier_tsv(path):
    rows = [l.rstrip('\n').split('\t') for l in open(path) if l.strip() and not l.startswith('#')]
    return pd.DataFrame([[x.strip() for x in r] for r in rows[3:]], columns=[x.strip() for x in rows[0]])

TEFF = float(vizier_tsv(os.path.join(ROOT, 'cache', 'tier3', 'phase4024', 'berger20_10714072.tsv')).Teff.iloc[0])
koi = pd.read_csv(os.path.join(ROOT, 'cache', 'archive_filter', 'nea_cumulative_koi.csv')).set_index('kepoi_name').loc['K04024.01']
P_K, T0_K = float(koi.koi_period), float(koi.koi_time0bk)
orb = pd.read_csv(os.path.join(ROOT, 'tier2_gaia_rows', 'nss_two_body_orbit.csv'), dtype={'source_id': str})
orb = orb[orb.source_id == SID].set_index('solution_type')
sb1, alt = orb.loc['SB1'], orb.loc['OrbitalAlternative']
plx = float(alt.parallax)

# ---- companion light (Mann+ 2015, as tier2.py) ----
mn = vizier_tsv(os.path.join(ROOT, 'other_queries', 'viz_mann15_stars.tsv'))
for c_ in ('Fbol', 'Teff', 'R', 'M', 'gmag', 'rmag'): mn[c_] = pd.to_numeric(mn[c_], errors='coerce')
mn = mn.dropna(subset=['Fbol', 'Teff', 'R', 'M', 'gmag', 'rmag'])
mn['d_pc'] = mn.R*6.957e10 * mn.Teff**2 * np.sqrt(5.670374e-5/(mn.Fbol*1e-8)) / 3.0857e18
mn['kp'] = np.where(mn.gmag - mn.rmag > 0.8, 0.2*mn.gmag + 0.8*mn.rmag, 0.1*mn.gmag + 0.9*mn.rmag)
mn['MKp'] = mn.kp - 5*np.log10(mn.d_pc/10)
R2 = float(np.polyval(np.polyfit(mn.M, mn.R, 2), M2)); MKP2 = float(np.polyval(np.polyfit(np.log10(mn.M), mn.MKp, 3), np.log10(M2)))
AV = float(vizier_tsv(os.path.join(ROOT, 'cache', 'tier2', 'viz_berger20_tier2.tsv')).set_index('KIC').loc[str(KIC), 'Avmag'])
MKP_TOT = float(koi.koi_kepmag) - 5*np.log10(1000/plx/10) - 0.859*AV
L2 = 10**(-0.4*(MKP2 - MKP_TOT)); DIL_MS = 1/(1 + L2/(1 - L2))   # L2 here is the companion's share of the total

# ---- light curves ----
def load(kind):
    t, f, q = [], [], []
    for fn in sorted(glob.glob(f'{LC}/{KIC}/kplr*_llc.fits')):
        with fits.open(fn) as h:
            d = h[1].data; ok = ((d['SAP_QUALITY'] & DROP) == 0) & np.isfinite(d[kind]) & np.isfinite(d['TIME'])
            t.append(np.asarray(d['TIME'][ok], float)); f.append(np.asarray(d[kind][ok], float)/np.nanmedian(d[kind][ok]) - 1)
            q.append(np.full(ok.sum(), h[0].header['QUARTER']))
    t, f, q = map(np.concatenate, (t, f, q)); o = np.argsort(t); return t[o], f[o], q[o]

def segments(t):
    cut = np.r_[0, np.where(np.diff(t) > 0.5)[0] + 1, len(t)]; seg = np.zeros(len(t), int); k = 0
    for a, b in zip(cut[:-1], cut[1:]):
        if t[b - 1] - t[a] < 3.0: seg[a:b] = -1; continue
        seg[a:b] = k; k += 1
    return seg

def base_matrix(t, seg):
    cols = []
    for s in range(seg.max() + 1):
        m = seg == s; x = np.zeros(len(t)); tm = t[m].mean(); span = max(np.ptp(t[m])/2, 1e-3)
        for p in range(4):
            c = np.zeros(len(t)); c[m] = ((t[m] - tm)/span)**p; cols.append(c)
    return np.stack(cols, 1)

def harm(t, P):   # columns: cos, sin at P; cos, sin at P/2; phase zero at the Kepler dip epoch
    ph = 2*np.pi*(t - T0_K)/P
    return np.stack([np.cos(ph), np.sin(ph), np.cos(2*ph), np.sin(2*ph)], 1)

# ---- orbit models ----
def kepler_E(M, e):
    E = M.copy()
    for _ in range(80): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    return E

def model(t, P, tp_bkjd, e, w_deg, K1=None, white_dwarf=False):
    M = 2*np.pi*(t - tp_bkjd)/P; E = kepler_E(M, e)
    nu = 2*np.arctan2(np.sqrt(1 + e)*np.sin(E/2), np.sqrt(1 - e)*np.cos(E/2)); w = np.radians(w_deg)
    a = (G*(M1 + M2)*MSUN*(P*86400)**2/(4*np.pi**2))**(1/3)
    if K1 is None: K1 = 2*np.pi*a*M2/(M1 + M2)/(P*86400)/np.sqrt(1 - e**2)/1e3
    vr = K1*(np.cos(nu + w) + e*np.cos(w)); r = a*(1 - e**2)/(1 + e*np.cos(nu)); th = nu + w - np.pi/2
    x = 6.62607e-34*2.99792458e8/(0.6e-6*1.380649e-23*TEFF); Bc = x*np.exp(x)/(np.exp(x) - 1)
    aE = 0.15*(15 + U_LD)*(1 + TAU)/(3 - U_LD)
    beam = -Bc*vr/C_KMS; ell = -aE*(M2/M1)*(R1*RSUN/r)**3*np.cos(2*th)
    refl = np.zeros_like(t) if white_dwarf else A_G*(R2*RSUN/r)**2*(1 - np.cos(th))/2
    dil = 1.0 if white_dwarf else DIL_MS
    return dict(beaming=beam*dil, ellipsoidal=ell*dil, reflection=refl*dil, total=(beam + ell + refl)*dil, B=Bc, aE=aE, K1=K1, a_R1=a/(R1*RSUN))

def basis(N):
    Q, _ = np.linalg.qr(N); return Q

def pfit(Q, y, H, ncols):   # harmonic fit with the nuisance columns projected out (same coefficients as one joint fit)
    yr = y - Q @ (Q.T @ y); Hr = H - Q @ (Q.T @ H); c, *_ = np.linalg.lstsq(Hr, yr, rcond=None); r = yr - Hr @ c
    s2 = np.sum(r**2)/(len(y) - ncols - H.shape[1]); cov = np.linalg.pinv(Hr.T @ Hr)*s2
    out = {}
    for j, tag in ((0, '1'), (2, '2')):
        a = np.hypot(c[j], c[j + 1]); out['A' + tag] = a*1e6
        out['A' + tag + '_err'] = np.sqrt((c[j]**2*cov[j, j] + c[j + 1]**2*cov[j + 1, j + 1])/max(a**2, 1e-30))*1e6
        out['phi' + tag] = np.degrees(np.arctan2(c[j + 1], c[j])) % 360
    out['rms'] = np.sqrt(np.mean(r**2))*1e6; out['resid'] = r; return out

def rot_cols(t, q, P):   # per-quarter sinusoids at P and P/2 (spot modulation changes from quarter to quarter)
    cols = []
    for Q_ in np.unique(q):
        m = (q == Q_).astype(float)
        for c in harm(t, P).T: cols.append(c*m)
    return np.stack(cols, 1)

rows = []
for kind in ('PDCSAP_FLUX', 'SAP_FLUX'):
    t, y, q = load(kind)
    keep = np.abs(((t - T0_K + P_K/2) % P_K) - P_K/2) > 0.12
    t, y, q = t[keep], y[keep], q[keep]; seg = segments(t); m = seg >= 0; t, y, q, seg = t[m], y[m], q[m], seg[m]
    for _ in range(3):   # 5-sigma clip on the residuals of the fit at Kepler's period
        B = base_matrix(t, seg); r = pfit(basis(B), y, harm(t, P_K), B.shape[1])['resid']; ok = np.abs(r) < 5*np.std(r)
        t, y, q, seg = t[ok], y[ok], q[ok], seg[ok]
    B = base_matrix(t, seg); QB = basis(B)
    lab = 'PDCSAP' if kind.startswith('PDC') else 'SAP'
    # strongest periodic signal between 2 and 20 d (one sinusoid, cubic per segment) and its stability from quarter to quarter
    yr = y - QB @ (QB.T @ y); grid = np.exp(np.linspace(np.log(2), np.log(20), 4000)); amp = []
    for pp in grid:
        H = harm(t, pp)[:, :2]; Hr = H - QB @ (QB.T @ H); c, *_ = np.linalg.lstsq(Hr, yr, rcond=None); amp.append(np.hypot(*c)*1e6)
    amp = np.array(amp); P_ROT = float(grid[amp.argmax()])
    pq = []
    for Q_ in np.unique(q):
        mq = q == Q_; Bq = base_matrix(t[mq], np.unique(seg[mq], return_inverse=True)[1]); f = pfit(basis(Bq), y[mq], harm(t[mq], P_ROT), Bq.shape[1]); pq.append((f['A1'], f['phi1']))
    pq = np.array(pq); ph = np.radians(pq[:, 1])
    rows.append(dict(flux=lab, what='strongest signal 2-20 d', period_name='periodogram peak', period_d=round(P_ROT, 4), A_P_ppm=round(float(amp.max()), 1),
                     median_amp_5_14d_ppm=round(float(np.median(amp[(grid > 5) & (grid < 14)])), 1),
                     per_quarter_amp_min=round(float(pq[:, 0].min()), 1), per_quarter_amp_median=round(float(np.median(pq[:, 0])), 1), per_quarter_amp_max=round(float(pq[:, 0].max()), 1),
                     per_quarter_phase_resultant=round(float(np.hypot(np.mean(np.cos(ph)), np.mean(np.sin(ph)))), 3), n_quarters=len(pq)))
    rng = np.random.default_rng(4024); trial = np.exp(rng.uniform(np.log(5), np.log(14), 1200))
    for mode in ('cubic per segment', 'cubic per segment + per-quarter sinusoids at the peak period and half'):
        N = B if mode == 'cubic per segment' else np.hstack([B, rot_cols(t, q, P_ROT)]); QN = basis(N); nc = N.shape[1]
        bad = lambda p: any(abs(p/x - 1) < 0.03 for x in (sb1.period, sb1.period/2, 2*sb1.period, P_K, alt.period)) or (mode != 'cubic per segment' and any(abs(p/x - 1) < 0.03 for x in (P_ROT, P_ROT/2, 2*P_ROT)))
        tr = [p for p in trial if not bad(p)][:400]
        ctl = np.array([[f['A1'], f['A2']] for f in (pfit(QN, y, harm(t, p), nc) for p in tr)]); c95, c99 = np.percentile(ctl, 95, 0), np.percentile(ctl, 99, 0)
        QJ = {}
        for Q_ in np.unique(q):
            mq = q != Q_; Bj = base_matrix(t[mq], np.unique(seg[mq], return_inverse=True)[1])
            Nj = Bj if mode == 'cubic per segment' else np.hstack([Bj, rot_cols(t[mq], q[mq], P_ROT)]); Nj = Nj[:, np.abs(Nj).sum(0) > 0]; QJ[Q_] = (mq, basis(Nj), Nj.shape[1])
        for pname, P in (('Kepler dip period', P_K), ('Gaia SB1', float(sb1.period)), ('Gaia OrbitalAlternative', float(alt.period))):
            f = pfit(QN, y, harm(t, P), nc)
            jkf = [pfit(Qj, y[mq], harm(t[mq], P), ncj) for mq, Qj, ncj in QJ.values()]
            jk = np.array([[g['A1'], g['A2']] for g in jkf]); n = len(jk); jerr = np.sqrt((n - 1)/n*np.sum((jk - jk.mean(0))**2, 0))
            dph = np.radians(np.array([g['phi1'] for g in jkf]) - f['phi1']); dph = np.angle(np.exp(1j*dph))
            jph = np.degrees(np.sqrt((n - 1)/n*np.sum((dph - dph.mean())**2)))
            rows.append(dict(flux=lab, what='measured', baseline=mode, period_name=pname, period_d=round(P, 6), A_P_ppm=round(f['A1'], 2), A_P_err_formal=round(f['A1_err'], 2),
                             A_P_err_jackknife=round(jerr[0], 2), phase_P_deg=round(f['phi1'], 1), A_half_ppm=round(f['A2'], 2), A_half_err_formal=round(f['A2_err'], 2),
                             A_half_err_jackknife=round(jerr[1], 2), phase_half_deg=round(f['phi2'], 1), ctl95_P=round(c95[0], 2), ctl99_P=round(c99[0], 2),
                             ctl95_half=round(c95[1], 2), ctl99_half=round(c99[1], 2), n_cadences=len(t), resid_rms_ppm=round(f['rms'], 1),
                             phase_P_err_jackknife_deg=round(float(jph), 1), ctl_frac_A_P_ge=round(float(np.mean(ctl[:, 0] >= f['A1'])), 4),
                             ctl_frac_A_half_ge=round(float(np.mean(ctl[:, 1] >= f['A2'])), 4), n_control=len(ctl)))
        # models projected on the same design (fit at the model's own period)
        for mname, o, K1, wd in (('SB1, main-sequence companion', sb1, float(sb1.semi_amplitude_primary), False), ('SB1, white dwarf', sb1, float(sb1.semi_amplitude_primary), True),
                                 ('OrbitalAlternative e 0.717, main-sequence companion', alt, None, False), ('OrbitalAlternative e 0.717, white dwarf', alt, None, True)):
            mm = model(t, float(o.period), float(o.t_periastron) + REF_BKJD, float(o.eccentricity), float(o.arg_periastron), K1, wd)
            # spread of the predicted phase and amplitude from Gaia's errors on P, t_periastron, e, omega (and K1), 200 draws
            rs = np.random.default_rng(7); draws = []
            for _ in range(200):
                g = lambda c: float(o[c]) + float(o[c + '_error'])*rs.standard_normal()
                Kd = None if K1 is None else K1 + float(o.semi_amplitude_primary_error)*rs.standard_normal()
                md = model(t, g('period'), g('t_periastron') + REF_BKJD, float(np.clip(g('eccentricity'), 0, 0.95)), g('arg_periastron'), Kd, wd)
                fd = pfit(QN, md['total'], harm(t, float(o.period)), nc); draws.append((fd['A1'], fd['phi1']))
            draws = np.array(draws); m0 = pfit(QN, mm['total'], harm(t, float(o.period)), nc)['phi1']
            dd_ = np.degrees(np.angle(np.exp(1j*np.radians(draws[:, 1] - m0))))
            spread = dict(model_A_P_p16=round(float(np.percentile(draws[:, 0], 16)), 1), model_A_P_p84=round(float(np.percentile(draws[:, 0], 84)), 1),
                          model_phase_P_sd_deg=round(float(np.std(dd_)), 1))
            for comp in ('beaming', 'ellipsoidal', 'reflection', 'total'):
                f = pfit(QN, mm[comp], harm(t, float(o.period)), nc)
                rows.append(dict(flux=lab, what='model ' + comp, baseline=mode, period_name=mname, period_d=round(float(o.period), 6), A_P_ppm=round(f['A1'], 2), phase_P_deg=round(f['phi1'], 1),
                                 A_half_ppm=round(f['A2'], 2), phase_half_deg=round(f['phi2'], 1), model_K1_kms=round(mm['K1'], 2), model_a_R1=round(mm['a_R1'], 2),
                                 model_beaming_coef=round(mm['B'], 2), model_alpha_ellip=round(mm['aE'], 2), model_R2=round(R2, 3), model_dilution=round(1.0 if wd else DIL_MS, 4), **(spread if comp == 'total' else {})))

out = pd.DataFrame(rows); out.to_csv(os.path.join(ROOT, 'tier3_koi4024_phase.csv'), index=False)
pd.set_option('display.width', 250)
print(out[out.what.str.startswith('strongest')].dropna(axis=1).to_string(index=False))
print(out[out.what == 'measured'][['flux', 'baseline', 'period_name', 'A_P_ppm', 'A_P_err_jackknife', 'ctl99_P', 'A_half_ppm', 'A_half_err_jackknife', 'ctl99_half']].to_string(index=False))
print(out[(out.what == 'model total') | (out.what == 'model beaming')][['flux', 'baseline', 'what', 'period_name', 'A_P_ppm', 'A_half_ppm']].to_string(index=False))
