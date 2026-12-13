"""Conjunction geometry of the stars with a Gaia DR4 orbit solution: which conjunction of the Gaia orbit falls nearest the Kepler
event, the impact parameter at each conjunction, and the Kepler depth against what a companion of Gaia's minimum mass would give
in front of the star and behind it.  One row per orbit star -> orbit_geometry.csv (read afterwards by results.py).
usage: python3 -I orbit_geometry.py <project_dir>
Nothing is fetched here.  Inputs: the saved Gaia tables (through results.py, which also supplies the orbit-selection rule's data),
other_queries/viz_berger20_orbit.tsv (stellar radius and extinction, Berger+ 2020), nea_stellar_orbit.csv (Kepler magnitude; DR25
radius as fallback), viz_mann15_stars.tsv (M dwarfs with measured radius, mass and synthetic g, r: Mann+ 2015) and the Kepler light
curves in lightcurves/.

Conventions
  Conjunction A is where true anomaly + omega = 90 deg, B where it is 270 deg, omega being the published arg_periastron.
  With omega measured from the true ascending node (radial velocity positive = receding), the star is farthest from us at A,
  so the companion is IN FRONT at A and BEHIND at B.  Astrometry alone cannot tell the two nodes apart (omega and omega + 180 deg
  give the same sky orbit), so the role is given only where Gaia also has a radial-velocity orbit: AstroSpectroSB1 as published,
  otherwise by comparing omega with that of the RVS or SB1 orbit (within 90 deg: as published; else swapped).
  Impact parameter b = (a/R1) (1-e^2)/(1 +- e sin omega) |cos i|   (+ at A, - at B), a from Kepler's third law with the star's
  mass and Gaia's minimum companion mass; given for i - 1 sigma, i, i + 1 sigma (e and omega at their published values).
  Depths, for a main-sequence companion of Gaia's minimum mass (radius R2 and Kepler-band brightness from the Mann+ 2015 M dwarfs):
    in front, full eclipse:  (R2/R1)^2 x (1 - F2/Ftot)      (uniform disc; limb darkening changes it by tens of per cent)
    behind, fully hidden:    F2/Ftot
  Ftot from the Kepler magnitude, Gaia parallax and extinction A_Kp = 0.859 A_V.  A heavier companion gives a deeper dip in both cases,
  so the table also gives the main-sequence companion mass that would reproduce the Kepler depth in front (full eclipse) and behind.
  sigma_to_eclipse: by how many sigma the inclination must move towards 90 deg before the discs overlap at that conjunction (0 = they do).
  Longest dip (full width at half depth) at a conjunction = 2 R1 / v, v = sky-plane orbital speed there (central crossing)."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import results as R, kepler_lc as K
OUT = sys.argv[1]; O = OUT + '/other_queries'; LC = OUT + '/lightcurves'
RSUN_AU = 1/215.032

def vizier_tsv(path):
    rows = [l.rstrip('\n').split('\t') for l in open(path) if l.strip() and not l.startswith('#')]
    return pd.DataFrame([[x.strip() for x in r] for r in rows[3:]], columns=[x.strip() for x in rows[0]])

# ---------- main-sequence companion: radius and absolute Kepler magnitude against mass (Mann+ 2015, 183 M dwarfs) ----------
mn = vizier_tsv(O + '/viz_mann15_stars.tsv')
for c_ in ('Fbol', 'Teff', 'R', 'M', 'gmag', 'rmag'): mn[c_] = pd.to_numeric(mn[c_], errors='coerce')
mn = mn.dropna(subset=['Fbol', 'Teff', 'R', 'M', 'gmag', 'rmag'])
mn['d_pc'] = mn.R*6.957e10 * mn.Teff**2 * np.sqrt(5.670374e-5/(mn.Fbol*1e-8)) / 3.0857e18     # distance implied by Fbol, Teff and R (the paper's own)
mn['kp'] = np.where(mn.gmag - mn.rmag > 0.8, 0.2*mn.gmag + 0.8*mn.rmag, 0.1*mn.gmag + 0.9*mn.rmag)   # Kepler magnitude from g, r (Brown+ 2011)
mn['MKp'] = mn.kp - 5*np.log10(mn.d_pc/10)
C_MKP = np.polyfit(np.log10(mn.M), mn.MKp, 3); C_R = np.polyfit(mn.M, mn.R, 2)
RMS_MKP = float(np.std(mn.MKp - np.polyval(C_MKP, np.log10(mn.M)))); RMS_R = float(np.std(mn.R/np.polyval(C_R, mn.M) - 1))
M_LO, M_HI = float(mn.M.min()), float(mn.M.max())
MG = np.linspace(M_LO, M_HI, 2000)
def mass_for(value, curve):
    """main-sequence mass at which curve (rising with mass) reaches value, as text; outside the calibrated range '<lo' or '>hi'"""
    if not np.isfinite(value): return ''
    return f'<{M_LO:.2f}' if value < curve[0] else f'>{M_HI:.2f}' if value > curve[-1] else f'{float(np.interp(value, curve, MG)):.2f}'
R1_FALLBACK = {4754691: (0.95, 'Kawahara & Masuda 2019 (not in Berger+ 2020)')}     # the candidate paper's own stellar radius
def companion(m2):
    """(radius [Rsun], absolute Kepler magnitude, inside the calibrated mass range?)"""
    m = float(np.clip(m2, M_LO, M_HI)); return float(np.polyval(C_R, m)), float(np.polyval(C_MKP, np.log10(m))), bool(M_LO <= m2 <= M_HI)

# ---------- star: radius, extinction, Kepler magnitude ----------
bg = vizier_tsv(O + '/viz_berger20_orbit.tsv'); bg = bg.assign(KIC=bg.KIC.astype(int), Rad=bg.Rad.astype(float), Avmag=bg.Avmag.astype(float)).set_index('KIC')
ks = pd.read_csv(O + '/nea_stellar_orbit.csv').set_index('kepid')

# ---------- edge-on control, matched in period, eccentricity and significance (see control_edgeon_long.py) ----------
ctl = pd.concat(pd.read_csv(f'{R.Q}/control_orb_{i}.csv', usecols=['period', 'eccentricity', 'inclination', 'significance']) for i in range(4)); ctl['d'] = (ctl.inclination - 90).abs()
def cell_chance(P, e, sig, incl):
    s = ctl[((ctl.period > 1300) == (P > 1300)) & ((ctl.eccentricity >= 0.5) == (e >= 0.5)) & ((ctl.significance >= 20) == (sig >= 20))]
    return float((s.d <= abs(incl - 90)).mean()), len(s)

def conj_offsets(o, t0s, P_fixed=None, n=20000, seed=1):
    """as results.conj_check (same random draws), but keeps both conjunctions: for the best-matching event time returns
    (t0, {'A': (offset, sigma), 'B': (offset, sigma)}, days from A to the next B with its sigma)"""
    r = np.random.default_rng(seed); gs = lambda v, e: r.normal(v, e if np.isfinite(e) else 0.0, n)
    P = gs(o.period, o.period_error) if P_fixed is None else np.full(n, float(P_fixed)); tp = R.REF_BKJD + gs(o.t_periastron, o.t_periastron_error)
    e = np.clip(gs(o.eccentricity, o.eccentricity_error), 0, 0.97); w = np.radians(gs(o.arg_periastron, o.arg_periastron_error))
    best = None; tcs = {}
    for lab, nu0 in (('A', np.pi/2), ('B', 3*np.pi/2)):
        nu = nu0 - w; E = 2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2), np.sqrt(1+e)*np.cos(nu/2)); tcs[lab] = tp + (E - e*np.sin(E))/(2*np.pi)*P
    for t0 in t0s:
        res = {}
        for lab, tc in tcs.items():
            k = np.round((np.median(tc) - t0)/np.median(P)); off = tc - k*P - t0
            res[lab] = (float(np.median(off)), max(float(0.5*(np.percentile(off, 84) - np.percentile(off, 16))), 1e-6))
        score = min(abs(a)/b for a, b in res.values())
        if best is None or score < best[0]: best = (score, t0, res)
    dAB = np.mod(tcs['B'] - tcs['A'], P)
    return best[1], best[2], float(np.median(dAB)), float(0.5*(np.percentile(dAB, 84) - np.percentile(dAB, 16)))

# radial-velocity orbits from outside Gaia: KIC -> (omega in deg, source).  KIC 3230491: fit to 20 APOGEE DR17 visit velocities
# (scripts/apogee_rv_period.py; omega 268-272 deg for every period the velocities allow).
EXT_RV = {3230491: (270.0, 'APOGEE DR17 visit velocities (orbit fitted here)')}

def geometry(s):
    """s: one row of results.d (star list joined to the Gaia match).  Returns the output row, or None if the star has no Gaia orbit."""
    k = int(s.kic); sid = s.source_id; o_all = R.orb[R.orb.source_id == sid]
    if not len(o_all): return None
    o = o_all.loc[o_all.assign(has_i=o_all.inclination.notna())[['has_i', 'significance']].sort_values(['has_i', 'significance'], ascending=False).index[0]]   # same rule as results.py
    c = R.longt[R.longt.kic == k]; U, low = R.period_union(c); t0s = R.distinct_times(c.t0_bkjd.dropna())
    perr = o.period_error if pd.notna(o.period_error) else 0.0
    PK = [(lo + hi)/2 for lo, hi in U if hi - lo < 1 and abs((lo + hi)/2 - o.period) <= 3*perr]
    mm = R.mas[R.mas.source_id == sid]
    m1 = s.mstar_msun if pd.notna(s.mstar_msun) else float(mm.m1.iloc[0]) if len(mm) and pd.notna(mm.m1.iloc[0]) else float(s.mass_flame) if pd.notna(s.mass_flame) else 1.0
    m2 = float(mm.m2_lower.iloc[0]) if len(mm) and pd.notna(mm.m2_lower.iloc[0]) else np.nan
    r = dict(kic=k, gaia_orbit=o.solution_type, gaia_period_d=round(o.period, 1), gaia_ecc=round(o.eccentricity, 2), gaia_omega_deg=round(o.arg_periastron, 1), gaia_omega_error_deg=round(o.arg_periastron_error, 1),
             gaia_incl_deg=round(o.inclination, 1), gaia_incl_error_deg=round(o.inclination_error, 1))
    # ----- companion in front or behind: only where a radial-velocity orbit fixes the node -----
    rv = R.rvo[R.rvo.source_id == sid]; sb1 = o_all[o_all.solution_type == 'SB1']
    if o.solution_type.startswith('AstroSpectro'): wrv, rvsrc = o.arg_periastron, 'combined astrometric + radial-velocity orbit'
    elif len(rv): wrv, rvsrc = float(rv.arg_periastron.iloc[0]), 'RVS orbit'
    elif len(sb1): wrv, rvsrc = float(sb1.arg_periastron.iloc[0]), 'SB1 orbit'
    elif k in EXT_RV: wrv, rvsrc = EXT_RV[k]
    else: wrv, rvsrc = np.nan, ''
    dw = (wrv - o.arg_periastron + 180) % 360 - 180 if np.isfinite(wrv) else np.nan
    if not np.isfinite(dw): roleA = roleB = 'not determined'
    elif abs(dw) <= 45: roleA, roleB = 'companion in front', 'companion behind'
    elif abs(dw) >= 135: roleA, roleB = 'companion behind', 'companion in front'
    else: roleA = roleB = 'not determined (RV and astrometric omega 45-135 deg apart)'
    r.update(rv_orbit=rvsrc if rvsrc else 'none', rv_omega_minus_gaia_omega_deg=round(dw, 0) if np.isfinite(dw) else np.nan, role_A=roleA, role_B=roleB)
    # ----- timing of each conjunction against the Kepler event -----
    if len(t0s) and np.isfinite(o.arg_periastron) and np.isfinite(o.t_periastron):
        t0, res, dAB, sAB = conj_offsets(o, t0s, P_fixed=PK[0] if PK else None)
        near = min(res, key=lambda x: abs(res[x][0])/res[x][1]); within = [x for x in 'AB' if abs(res[x][0]) < 2*res[x][1]]
        r.update(event_bkjd=round(t0, 2), carried_with='Kepler period' if PK else 'Gaia period', A_offset_d=round(res['A'][0]), A_sigma_d=round(res['A'][1]), B_offset_d=round(res['B'][0]), B_sigma_d=round(res['B'][1]),
                 conj_nearest=near, conj_within_2sigma=' and '.join(within) if within else 'neither', days_A_to_B=round(dAB), days_A_to_B_sigma=round(sAB))
    else: t0, near = (t0s[0] if len(t0s) else np.nan), None
    # ----- impact parameter at each conjunction -----
    R1, r1src = (bg.Rad[k], 'Berger+ 2020') if k in bg.index else R1_FALLBACK[k] if k in R1_FALLBACK else (float(ks.radius[k]), 'Kepler DR25 stellar table')
    Av = bg.Avmag[k] if k in bg.index else float(ks.av[k])
    R2, MKp2, inrange = companion(m2) if np.isfinite(m2) else (np.nan, np.nan, False)
    a_au = ((m1 + (m2 if np.isfinite(m2) else 0.0)) * (o.period/365.25)**2)**(1/3); aR = a_au/RSUN_AU/R1
    e, w = o.eccentricity, np.radians(o.arg_periastron); sep = {'A': (1 - e**2)/(1 + e*np.sin(w)), 'B': (1 - e**2)/(1 - e*np.sin(w))}
    incs = (o.inclination - o.inclination_error, o.inclination, o.inclination + o.inclination_error); kk = R2/R1 if np.isfinite(R2) else 0.0
    r.update(m1_msun=round(m1, 2), m2_min_msun=round(m2, 3), r1_rsun=round(R1, 2), r1_from=r1src, r2_rsun=round(R2, 2), a_over_r1=round(aR, 1))
    for x in 'AB':
        b = [aR*sep[x]*abs(np.cos(np.radians(i))) for i in incs]; bmin = 0.0 if (incs[0] - 90)*(incs[2] - 90) <= 0 else min(b)
        v = 2*np.pi*a_au/RSUN_AU/o.period * (1 + (1 if x == 'A' else -1)*e*np.sin(w))/np.sqrt(1 - e**2)      # Rsun per day
        crit = np.degrees(np.arcsin(min(1.0, (1 + kk)/(aR*sep[x]))))      # discs overlap when |i - 90| is below this
        r.update({f'b_{x}_i_minus_1sigma': round(b[0], 2), f'b_{x}': round(b[1], 2), f'b_{x}_i_plus_1sigma': round(b[2], 2),
                  f'sigma_to_eclipse_{x}': round(max(0.0, abs(o.inclination - 90) - crit)/o.inclination_error, 1), f'longest_dip_{x}_h': round(24*2*R1/v, 1)})
    # ----- depths: Kepler event against a companion of Gaia's minimum mass in front and behind -----
    if np.isfinite(m2):
        MKp_tot = float(ks.kepmag[k]) - 5*np.log10(1000/o.parallax/10) - 0.859*Av; fr = min(1.0, 10**(-0.4*(MKp2 - MKp_tot)))
        r.update(depth_front_full_ppm=round(1e6*kk**2*(1 - fr)), depth_behind_ppm=round(1e6*fr), companion_mass_in_calibrated_range=inrange)
    # the dip measured in the light curve: the event used for the timing if it is clean, else the cleanest other published event
    t, f, q, rb = K.load(LC, k); cand = []
    for tt in ([t0] if np.isfinite(t0) else []) + [x for x in t0s if x != t0]:
        m = K.measure(t, f, tt)
        if m: cand.append((bool(rb[np.abs(t - m['tmin']) < m['fwhm_d']/2].mean() > 0.5), bool(tt != t0), m, tt))
    if cand:
        art, other, m, tt = sorted(cand, key=lambda x: x[:2])[0]; snr = m['depth']/(m['noise']/np.sqrt(m['n_in']))
        note = [f'timing used the event at {t0:.2f}, whose cadences carry rolling-band flags (likely artifact); depth is of the event at {tt:.2f}'] * int(other) + ['rolling-band flags on the dip: likely artifact'] * int(art) + ['weak'] * int(snr < 12)
        r.update(kepler_dip_bkjd=round(m['tmin'], 2), kepler_depth_ppm=round(1e6*m['depth']), kepler_dip_width_h=round(24*m['fwhm_d'], 1), kepler_dip_snr=round(snr), kepler_dip_note='; '.join(note))
        if 'depth_behind_ppm' in r:
            r.update(depth_over_front=round(1e6*m['depth']/max(r['depth_front_full_ppm'], 1), 2), depth_over_behind=round(1e6*m['depth']/max(r['depth_behind_ppm'], 1), 2),
                     m2_for_depth_front_msun=mass_for(R1*np.sqrt(m['depth']), np.polyval(C_R, MG)), m2_for_depth_behind_msun=mass_for(-(MKp_tot - 2.5*np.log10(m['depth'])), -np.polyval(C_MKP, np.log10(MG))))
    pc, nc = cell_chance(o.period, o.eccentricity, o.significance, o.inclination)
    r.update(edge_on_chance_cell=round(pc, 3), edge_on_cell_n=nc)
    return r

if __name__ == '__main__':
    print(f'# companion relation from {len(mn)} M dwarfs, {M_LO:.2f}-{M_HI:.2f} Msun: scatter {RMS_MKP:.2f} mag in Kepler magnitude, {RMS_R*100:.0f}% in radius; '
          + ', '.join(f'{m_:.1f} Msun -> R {companion(m_)[0]:.2f} Rsun, M_Kp {companion(m_)[1]:.1f}' for m_ in (0.1, 0.2, 0.3, 0.5)))
    rows = [x for x in (geometry(s) for s in R.d[R.d.source_id.notna()].itertuples()) if x]
    g = pd.DataFrame(rows); assert g.kic.is_unique and len(g) == R.d.source_id.isin(R.orb.source_id).sum(), 'one row per star with a Gaia orbit'
    for c_ in ('A_offset_d', 'A_sigma_d', 'B_offset_d', 'B_sigma_d', 'days_A_to_B', 'days_A_to_B_sigma', 'depth_front_full_ppm', 'depth_behind_ppm', 'kepler_depth_ppm', 'kepler_dip_snr', 'rv_omega_minus_gaia_omega_deg'):
        g[c_] = g[c_].astype('Int64')
    g.to_csv(OUT + '/orbit_geometry.csv', index=False); print(g.to_csv(index=False), end='')
