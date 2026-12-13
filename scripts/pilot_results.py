"""Pilot v2: conservative (about 90% completeness) detection limits and verdicts for 10 Kepler long-period
candidates against Gaia DR4, evaluated across each candidate's period range."""
import sys, numpy as np, pandas as pd
S, OUT = sys.argv[1], sys.argv[2]
Q = OUT + '/gaia_queries'
MJ = 1047.57                          # Jupiter masses per solar mass
SPAN_D = 5.5 * 365.25                 # Gaia DR4 time span (66 months); beyond this only an acceleration signal is possible
REF_BKJD = 2457936.875 - 2454833.0    # Gaia DR4 reference epoch J2017.5 in Kepler BKJD

# ---------- completeness thresholds, from counts of published DR4 solutions in the Kepler field ----------
# Comparing counts per unit significance with a power law fitted at high significance gives, for edge-on orbits,
# roughly 25% recovered at 5 (the publication floor), 50% at 8, 80-90% at 15 and 88-100% at 20;
# for accelerations 41-64% at 5, 86-98% at 20 and ~100% at 25.  (see calib_sig_hist_orbits.csv, calib_*join.csv)
S_FLOOR = 5.0      # publication floor (for reference only)
S_ORB = 20.0       # orbit channel: a0 / sigma_a0 adopted for ~90% completeness
S_ACC = 25.0       # acceleration channel: |g| / sigma_g adopted, combined with the least favourable 10% of orbital phases

# ---------- orbit-size uncertainty: sigma_a0 = R(P) * sigma_parallax(single-star fit) ----------
# R from published edge-on (70<i<110 deg) 'Orbital' solutions of any eccentricity in the Kepler field.
cal = pd.read_csv(Q + '/calib_orbits_edgeon_alle_join.csv')
cal['R_single'] = cal.semi_major_axis_error / cal.plx_err_single
cal['R_orbit'] = cal.semi_major_axis_error / cal.plx_err_orbit
cal['k'] = cal.plx_err_orbit / cal.plx_err_single
EDGES = [0, 300, 410, 650, 900, 1200, 1500, 1650, 1800, 1900, SPAN_D]
cal['pb'] = pd.cut(cal.period, EDGES); clean = cal[cal.ruwe_single < 1.15]   # single-star error not inflated by the orbit itself
rt = pd.DataFrame({'n': cal.groupby('pb', observed=True).size(),
                   'R50': clean.groupby('pb', observed=True).R_single.median(),
                   'R84_clean': clean.groupby('pb', observed=True).R_single.quantile(0.84),
                   'R84_all': cal.groupby('pb', observed=True).R_orbit.quantile(0.84) * clean.groupby('pb', observed=True).k.median()})
rt['R84'] = rt[['R84_clean', 'R84_all']].max(axis=1)      # the larger of the two estimates, to stay conservative
def R_of(P, col='R84'):
    return float(rt[col].iloc[min(np.searchsorted(EDGES, P, side='left') - 1, len(rt) - 1)])

# ---------- acceleration channel (DR4 model: g/2 (t^2-TA^2) + gdot/6 (t^2-TB^2) t, TA=1.5 yr, TB=2 yr) ----------
SIG_G = 0.89                          # sigma(acceleration component)/sigma(parallax) [yr^-2]; DR4 JerkColour solutions, Kepler field
t = np.linspace(-2.94, 2.55, 400)     # yr from J2017.5 (2014-07-25 .. 2020-01-20)
A = np.c_[np.ones_like(t), t, 0.5*(t**2 - 1.5**2), (t**2 - 2.0**2)*t/6.0]
cov = np.linalg.inv(A.T @ A); SG_REL = np.sqrt(cov[3, 3] / cov[2, 2])
_cache = {}
def acc_response(P, pct):
    """significance of max(acceleration, jerk) per unit a0/sigma_parallax; percentile over the unknown orbital phase"""
    key = (round(P), pct)
    if key not in _cache:
        s = []
        for ph in np.linspace(0, 2*np.pi, 73)[:-1]:
            c = np.linalg.lstsq(A, np.sin(2*np.pi*t*365.25/P + ph), rcond=None)[0]
            s.append(max(abs(c[2])/SIG_G, abs(c[3])/(SIG_G*SG_REL)))
        _cache[key] = float(np.percentile(s, pct))
    return _cache[key]

def a0_of(m2, m1, P, plx):
    """photocentre semi-major axis [mas]; companion dark below 0.08 Msun, main-sequence flux ratio q^4.5 above"""
    q = m2/m1; l = 0.0 if m2 < 0.08 else min(q, 1.0)**4.5
    return plx * ((m1 + m2) * (P/365.25)**2)**(1/3) * abs(q/(1+q) - l/(1+l))
GRID = np.logspace(-4, 0.5, 3000)
def mass_for(a0lim, m1, P, plx):
    ok = [m for m in GRID if m <= max(m1, 0.08) and a0_of(m, m1, P, plx) >= a0lim]
    return min(ok) if ok else np.inf           # inf: no dark or main-sequence companion would reach the limit

def limit(P, m1, plx, sp, G, conservative=True):
    """(mass limit [Msun], channel, a0 limit [mas]) at period P.
    Within the Gaia span either an orbit or an acceleration solution could reveal the companion, so the smaller a0 limit applies.
    Beyond the span only an acceleration signal is possible."""
    out = {}
    if P <= SPAN_D and plx/sp > max(7.0, 700.0/P**(2/3)) and G < 16.5:
        out['orbit'] = (S_ORB * R_of(P, 'R84') if conservative else S_FLOOR * R_of(P, 'R50')) * sp
    if plx/sp > 20 and plx > 0.5 and G < 18:
        out['acceleration'] = (S_ACC / acc_response(P, 10) if conservative else S_FLOOR / acc_response(P, 50)) * sp
    if not out: return np.inf, 'none', np.nan
    ch = min(out, key=out.get)
    return mass_for(out[ch], m1, P, plx), ch, out[ch]

def fm(m):
    if not np.isfinite(m): return 'no limit'
    return f'{m*MJ:.0f} MJup' if m*MJ < 100 else f'{m:.2f} Msun'
mj = lambda m: round(m*MJ, 1) if np.isfinite(m) else np.nan

# ---------- inputs ----------
stars = pd.read_csv(OUT + '/stars_merged.csv'); longt = pd.read_csv(OUT + '/candidates_long.csv')
m = pd.read_csv(Q + '/pilot_match.csv')
asa = pd.read_csv(Q + '/pilot_all_source_astrometry.csv').add_suffix('_single').rename(columns={'source_id_single': 'source_id'})
flg = pd.read_csv(Q + '/pilot_all_source_flags.csv')[['source_id', 'non_single_star']]
orb = pd.read_csv(Q + '/pilot_nss_two_body_orbit.csv'); mas = pd.read_csv(Q + '/pilot_nss_masses.csv'); rp = pd.read_csv(Q + '/pilot_nss_resolved_pair.csv')
for t_ in ['nss_acceleration_astro', 'gaia_exoplanet_candidates', 'nss_multiple_orbits', 'nss_non_linear_spectro', 'nss_vim_fl', 'nss_two_body_orbit_supp',
           'nss_acceleration_astro_supp', 'nss_multiple_orbits_supp', 'rvs_two_body_orbit', 'vari_planetary_transit']:
    assert len(pd.read_csv(f'{Q}/pilot_{t_}.csv')) == 0, t_       # no pilot star appears in these tables
d = m.merge(stars, on='kic').merge(asa, on='source_id').merge(flg, on='source_id')
# positive controls: chosen for the pilot because the discovery papers themselves mark the event as a likely stellar eclipse
CONTROLS = {3346436: 'positive control: KM19 flagged sample, eclipsing-body radius 125 Rearth',
            10602068: 'positive control: FM16 planet probability 4e-9, H19 false-alarm probability 1.0'}
T0 = {3346436: 996.3255, 10602068: 830.8089}      # Kepler mid-event times (BKJD): KM19 flagged table; Herman19 table
M1_FALLBACK = {10602068: (float(mas.loc[mas.source_id == 2128505978527060864, 'm1'].iloc[0]), 'Gaia DR4 nss_masses')}

def conj_check(o, t0, n=20000, seed=1):
    """offset (days) between the Kepler event and the nearer conjunction of the Gaia orbit; independent Gaussian errors"""
    r = np.random.default_rng(seed)
    P = r.normal(o.period, o.period_error, n); tp = REF_BKJD + r.normal(o.t_periastron, o.t_periastron_error, n)
    e = np.clip(r.normal(o.eccentricity, o.eccentricity_error, n), 0, 0.97); w = np.radians(r.normal(o.arg_periastron, o.arg_periastron_error, n))
    best = None
    for nu0 in (np.pi/2, 3*np.pi/2):
        nu = nu0 - w; E = 2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2), np.sqrt(1+e)*np.cos(nu/2)); M = E - e*np.sin(E)
        tc = tp + M/(2*np.pi)*P; k = np.round((np.median(tc) - t0)/np.median(P)); off = tc - k*P - t0
        res = (float(np.median(off)), float(0.5*(np.percentile(off, 84) - np.percentile(off, 16))))
        if best is None or abs(res[0])/res[1] < abs(best[0])/best[1]: best = res
    return best

rows = []
for _, s in d.sort_values('kic').iterrows():
    k = int(s.kic); plx, sp, G = s.parallax_single, s.parallax_error_single, s.phot_g_mean_mag
    m1, m1src = (s.mstar_msun, s.mstar_from) if np.isfinite(s.mstar_msun) else M1_FALLBACK[k]
    P, lo, hi = s.adopted_period_d, s.adopted_period_lo_d, s.adopted_period_hi_d
    lower_only = 'lower limit' in s.adopted_period_kind
    args = (m1, plx, sp, G)
    mb, chb, a0b = limit(P, *args); floor = limit(P, *args, conservative=False)[0]
    grid = np.unique(np.r_[np.linspace(lo, hi, 200), P, [e_ for e_ in EDGES[1:] if lo <= e_ <= hi], [SPAN_D + 1e-6] if lo <= SPAN_D < hi else []]) if np.isfinite(hi) else np.array([P])
    lim = np.array([limit(x, *args)[0] for x in grid]); iw, ib = int(np.argmax(lim)), int(np.argmin(lim))
    if lower_only: span_txt, frac = 'period is only a lower limit (unbounded above)', np.nan
    elif hi <= SPAN_D: span_txt, frac = 'whole period range within the 5.5 yr span', 0.0
    elif lo > SPAN_D: span_txt, frac = 'whole period range EXCEEDS the 5.5 yr span: acceleration signal only', 1.0
    else:
        frac = float(np.mean(np.linspace(lo, hi, 2000) > SPAN_D))
        span_txt = f'period range crosses the 5.5 yr span ({frac*100:.0f}% of the 68% range is beyond it, where only an acceleration signal is possible)'
    lists = s.lists.replace('KawaharaMasuda19', 'KM19').replace('ForemanMackey16', 'FM16').replace('HansenDittmann26', 'HD26').replace('Wang15', 'W15').replace('Uehara16', 'U16').replace('Herman19', 'H19')
    has_rp = bool((rp.source_id == s.source_id).any())
    r = dict(kic=k, role=CONTROLS.get(k, 'candidate'), lists=lists, cand_period_d=P, cand_period_lo_d=lo, cand_period_hi_d=hi, cand_period_kind=s.adopted_period_kind,
             cand_period_from=s.adopted_from, cand_radius_rearth=s.adopted_rp_rearth, gaia_dr4_source_id=int(s.source_id),
             match_sep_arcsec=round(s.sep_kic_epoch_arcsec, 2), g_minus_kp=round(s.dmag_g_minus_kp, 2), n_gaia_within_5arcsec=int(s.n_gaia_within_5arcsec),
             g_mag=round(G, 2), parallax_mas=round(plx, 3), parallax_error_mas=round(sp, 4), distance_pc=round(1000/plx),
             ruwe_single=round(s.ruwe_single, 3), excess_noise_mas=round(s.astrometric_excess_noise_single, 3), gof_al_single=round(s.astrometric_gof_al_single, 1),
             visibility_periods=int(s.visibility_periods_used_single), rv_error_kms=s.radial_velocity_error, rv_n_transits=s.rv_nb_transits, rv_renorm_gof=s.rv_renormalised_gof,
             nss_flag=int(s.non_single_star), resolved_pair_entry=has_rp,
             searched_for_orbits_in_dr4=bool(G < 16.5 and plx > 0.1 and s.visibility_periods_used_single > 12 and s.astrometric_params_single == 95),
             mstar_msun=round(m1, 2), mstar_from=m1src,
             period_vs_gaia_span=span_txt, frac_period_range_beyond_span=frac,
             limit90_at_best_period_mjup=mj(mb), limit90_channel_at_best_period=chb, a0_limit90_at_best_period_mas=round(a0b, 3) if np.isfinite(a0b) else np.nan,
             limit90_weakest_in_range_mjup=np.nan if lower_only else mj(lim[iw]), period_of_weakest_limit_d=np.nan if lower_only else round(grid[iw]),
             limit90_strongest_in_range_mjup=mj(lim[ib]), period_of_strongest_limit_d=round(grid[ib]),
             publication_floor_at_best_period_mjup=mj(floor), channel_at_weakest_limit=(limit(grid[iw], *args)[1] if not lower_only else ''),
             a0_of_1mjup_uas=round(1000*a0_of(1/MJ, m1, P, plx), 2))
    o = orb[orb.source_id == s.source_id]; notes = []
    if has_rp:
        x = rp[rp.source_id == s.source_id].iloc[0]
        notes.append(f'This is the pilot star with the Gaia resolved-pair entry: a co-moving companion {x.separation/1000:.2f} arcsec ({x.separation_au:.0f} au) away, far outside the candidate orbit')
    if len(o):
        o = o.iloc[0]; mm_ = mas[mas.source_id == s.source_id].iloc[0]; off, sig = conj_check(o, T0[k])
        edge = abs(o.inclination - 90) < max(3*o.inclination_error, 5)
        inr = [f'{c.source} ({c.period_lo_d:.0f}-{c.period_hi_d:.0f} d)' for c in longt[longt.kic == k].itertuples()
               if np.isfinite(c.period_lo_d) and np.isfinite(c.period_hi_d) and c.period_lo_d - 2*o.period_error <= o.period <= c.period_hi_d + 2*o.period_error]
        allr = '; '.join(f'{c.source} {c.period_lo_d:.0f}-{c.period_hi_d:.0f} d' for c in longt[longt.kic == k].itertuples())
        r.update(gaia_solution=f'{o.solution_type} ({o.subtype})', gaia_period_d=round(o.period, 1), gaia_period_error_d=round(o.period_error, 1), gaia_a0_mas=round(o.semi_major_axis, 3),
                 gaia_significance=round(o.significance, 1), gaia_ecc=round(o.eccentricity, 2), gaia_incl_deg=round(o.inclination, 1), gaia_incl_error_deg=round(o.inclination_error, 1),
                 gaia_m2_lower_msun=round(mm_.m2_lower, 3), gaia_m2_upper_msun=round(mm_.m2_upper, 2), conj_offset_d=round(off), conj_offset_sigma_d=round(sig))
        tim = f'Gaia orbit puts a conjunction {abs(off):.0f} d {"after" if off > 0 else "before"} the Kepler event (uncertainty {sig:.0f} d)'
        if edge and abs(off) < 2*sig:
            v = 'STELLAR COMPANION'
            why = (f'Gaia orbit P={o.period:.0f}+/-{o.period_error:.0f} d, i={o.inclination:.0f} deg (edge-on), significance {o.significance:.0f}, companion >= {mm_.m2_lower:.2f} Msun. {tim}. '
                   + (f'Gaia period agrees with the single-transit range of {", ".join(inr)}.' if inr else f'Gaia period is outside the published single-transit 68% range ({allr}); those estimates assume a near-circular planet orbit and Gaia finds e={o.eccentricity:.2f}.'))
        else: v, why = 'GAIA ORBIT, NOT MATCHED', f'Gaia orbit P={o.period:.0f} d does not line up with the Kepler event. {tim}.'
    else:
        r['gaia_solution'] = 'ResolvedPair (wide companion only)' if has_rp else 'none'
        w = lim[iw] if not lower_only else np.inf      # verdict uses the weakest limit across the period range
        rng_txt = f'{fm(lim[ib])} to {fm(lim[iw])} across the period range' if not lower_only and len(grid) > 1 and lim[iw] > 1.05*lim[ib] else fm(mb)
        if lower_only:
            v = 'NOT CONSTRAINED'
            at_min = f'the ~90% limit is {fm(mb)}' if np.isfinite(mb) else f'no dark or main-sequence companion reaches the ~90% level (publication floor {fm(floor)})'
            why = f'No Gaia signal. The period is only a lower limit; at that minimum ({P:.0f} d) {at_min}, and the limit weakens without bound for longer periods (beyond 5.5 yr only an acceleration signal is possible).'
        elif not np.isfinite(w): v, why = 'NOT TESTABLE', f'No Gaia signal, but no dark or main-sequence companion at this orbit reaches the ~90% level{"" if not np.isfinite(lim[ib]) else " over part of the period range (best case " + fm(lim[ib]) + ")"}. A companion above {fm(floor)} could have been published, but at the publication floor only about a quarter are.'
        elif w*MJ <= 13: v, why = 'PLANETARY MASS REQUIRED', f'No Gaia signal; ~90% limit {rng_txt}.'
        elif w*MJ <= 80: v, why = 'STAR EXCLUDED', f'No Gaia signal; ~90% limit {rng_txt}. A stellar companion is excluded; a planet or brown dwarf is allowed.'
        else: v, why = 'WEAK LIMIT', f'No Gaia signal; ~90% limit {rng_txt}. Only stellar companions above that would have been found.'
        if not lower_only and frac > 0: notes.append(span_txt[0].upper() + span_txt[1:])
        if np.isfinite(w) and any(abs(w*MJ/b - 1) < 0.25 for b in (13, 80)): notes.append('Weakest limit is within 25% of a class boundary, so the class is marginal')
    r.update(verdict=v, verdict_basis=why + (' ' + '. '.join(notes) + '.' if notes else ''))
    rows.append(r)
res = pd.DataFrame(rows); res.to_csv(OUT + '/pilot_results.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 400)
print(rt.round(2).to_string())
print('acceleration response per unit a0/sigma_plx, p10 and p50 over phase, at 2100/2500/3000/4000/6000 d:', [(round(acc_response(p, 10), 3), round(acc_response(p, 50), 3)) for p in (2100, 2500, 3000, 4000, 6000)])
print(res[['kic', 'cand_period_d', 'cand_period_lo_d', 'cand_period_hi_d', 'limit90_at_best_period_mjup', 'limit90_channel_at_best_period', 'limit90_strongest_in_range_mjup', 'limit90_weakest_in_range_mjup', 'period_of_weakest_limit_d', 'frac_period_range_beyond_span', 'publication_floor_at_best_period_mjup', 'verdict']].to_string(index=False))
for _, r in res.iterrows(): print(r.kic, '|', r.role.split(':')[0], '|', r.verdict, '|', r.verdict_basis)
