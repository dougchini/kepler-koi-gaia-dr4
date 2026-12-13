"""Kepler long-cadence light curves (MAST files saved by lc_get.sh in <project_dir>/lightcurves/<kic>/): loading and dip measurement.
Nothing is fetched here.  Times are BKJD (BJD - 2454833).  Flux is PDCSAP, each quarter divided by its median.  Cadences with a
non-finite flux or one of the quality flags in DROP are dropped.  Kept although flagged: reaction-wheel zero crossing (16), cosmic-ray
hits (128, 8192), and rolling-band electronic noise (131072 in the aperture, 262144 in the mask); the rolling-band flags are
returned so that a dip made of flagged cadences can be called a likely artifact."""
import glob, numpy as np
from astropy.io import fits
CAD = 0.0204340      # long-cadence step [d]
DROP = 1 | 2 | 4 | 8 | 32 | 64 | 256 | 1024 | 2048 | 4096 | 16384 | 32768 | 65536   # attitude tweak, safe mode, coarse point, Earth point, desaturation, argabrightening, manual exclude, sensitivity dropout, impulsive outlier, detector anomaly, no fine point, no data
ROLLING = 131072 | 262144

def load(lcdir, kic):
    """returns time, flux, quarter, rolling-band flag (bool) for one star, time-ordered"""
    t, f, q, rb = [], [], [], []
    for fn in sorted(glob.glob(f'{lcdir}/{kic}/kplr*_llc.fits')):
        with fits.open(fn) as h:
            d = h[1].data; ok = ((d['SAP_QUALITY'] & DROP) == 0) & np.isfinite(d['PDCSAP_FLUX']) & np.isfinite(d['TIME'])
            t.append(np.asarray(d['TIME'][ok], float)); f.append(np.asarray(d['PDCSAP_FLUX'][ok], float)/np.nanmedian(d['PDCSAP_FLUX'][ok]))
            q.append(np.full(ok.sum(), h[0].header['QUARTER'])); rb.append((d['SAP_QUALITY'][ok] & ROLLING) != 0)
    t, f, q, rb = np.concatenate(t), np.concatenate(f), np.concatenate(q), np.concatenate(rb); o = np.argsort(t)
    return t[o], f[o], q[o], rb[o]

def flatten(t, f, win=5.0):
    """flux divided by a running median over +-win/2 days (a dip much shorter than win/2 survives); returns flattened flux - 1"""
    out = np.empty_like(f); lo = np.searchsorted(t, t - win/2); hi = np.searchsorted(t, t + win/2)
    for i in range(len(t)): out[i] = f[i]/np.median(f[lo[i]:hi[i]]) - 1
    return out

def measure(t, f, t0, search=1.5, W=4.0):
    """Depth and duration of the dip nearest t0.  Baseline: quadratic through the points between X and X+W days from the dip centre,
    X = full width at half depth (first pass 2 d).  Returns dict(tmin, depth = baseline minus the median of the points in the central
    half of the dip, depth_min, fwhm_d, noise = scatter of baseline residuals, n_in = points inside the half-depth width) or None."""
    X, tc = 2.0, t0
    for _ in range(3):
        m = (np.abs(t - tc) < X + W); tt, ff = t[m], f[m]
        if m.sum() < 20: return None
        base = (np.abs(tt - tc) > X)
        if base.sum() < 10: return None
        c = np.polyfit(tt[base] - tc, ff[base], 2); r = ff/np.polyval(c, tt - tc) - 1; noise = 1.4826*np.median(np.abs(r[base] - np.median(r[base])))
        near = np.abs(tt - t0) < search
        if near.sum() < 3: return None
        sm = np.convolve(r, np.ones(3)/3, mode='same'); i0 = np.flatnonzero(near)[np.argmin(sm[near])]; dmin = -sm[i0]
        if dmin <= 0: return None
        lo = i0
        while lo > 0 and sm[lo - 1] < -dmin/2 and tt[lo] - tt[lo - 1] < 5*CAD: lo -= 1
        hi = i0
        while hi < len(tt) - 1 and sm[hi + 1] < -dmin/2 and tt[hi + 1] - tt[hi] < 5*CAD: hi += 1
        fwhm = tt[hi] - tt[lo] + CAD; tc = 0.5*(tt[hi] + tt[lo]); core = np.abs(tt - tc) < fwhm/4 + CAD/2
        res = dict(tmin=float(tc), depth=float(-np.median(r[core])), depth_min=float(dmin), fwhm_d=float(fwhm), noise=float(noise), n_in=int(hi - lo + 1))
        X = max(1.0, 1.0*fwhm)
    return res

def box_search(t, r, durations=(0.25, 0.5, 1.0, 2.0)):
    """Box-shaped dip statistic on flattened flux r: for each duration the mean of r in a sliding box and its signal-to-noise
    (box mean over point scatter/sqrt(n), scatter = 1.4826 MAD of r).  Returns (sigma_point, list of (duration, centre times, mean, snr))."""
    s = 1.4826*np.median(np.abs(r - np.median(r))); out = []; cs = np.concatenate([[0.0], np.cumsum(r)])
    for D in durations:
        lo = np.searchsorted(t, t - D/2); hi = np.searchsorted(t, t + D/2); n = hi - lo
        mean = (cs[hi] - cs[lo])/np.maximum(n, 1); snr = np.where(n >= 0.6*D/CAD, -mean/(s/np.sqrt(np.maximum(n, 1))), 0.0)
        out.append((D, t, mean, snr))
    return s, out
