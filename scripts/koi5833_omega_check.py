"""Check of the periastron-angle convention behind the front/behind roles in orbit_geometry.csv, for the 19 Gaia orbit stars.
usage: python3 -I koi5833_omega_check.py <project_dir>      -> <project_dir>/koi5833_omega_convention.csv
Nothing is fetched.  Inputs: gaia_queries/full_{match,nss_two_body_orbit,rvs_two_body_orbit,nss_masses}.csv, orbit_geometry.csv.

What the Gaia DR4 documentation says (pages saved in gaia_queries/doc_pages/):
  nss_two_body_orbit: Campbell elements of the PHOTOCENTRE orbit about the barycentre.  arg_periastron is counted from the
    ascending node (objects receding) when a spectroscopic orbit exists; otherwise from the node whose position angle is in
    0-180 deg, i.e. either node: omega is known only modulo 180 deg for astrometry-only solutions.
  rvs_two_body_orbit (LIA, Bashi et al. 2026, arXiv 2612.02782): P, T0, e, omega, i are copied from a PRELIMINARY astrometric
    solution; K1 (primary) is fitted with either sign and the table gives |K1| with omega shifted by 180 deg where K1 < 0, so
    the published omega is the primary's, counted from the true ascending node.  Users are asked to keep only rows with
    |P_LIA - P_NSS| < 3 sigma_P,NSS and |e_LIA - e_NSS| < 3 sigma_e,NSS (their eq. 10).
This table gives, per star, the quantities on which the role rests."""
import sys, numpy as np, pandas as pd
OUT = sys.argv[1]; Q = OUT + '/gaia_queries'
m = pd.read_csv(Q + '/full_match.csv')[['kic', 'source_id']]
nss = pd.read_csv(Q + '/full_nss_two_body_orbit.csv'); rvs = pd.read_csv(Q + '/full_rvs_two_body_orbit.csv'); mas = pd.read_csv(Q + '/full_nss_masses.csv')
g = pd.read_csv(OUT + '/orbit_geometry.csv')
rows = []
for s in g.itertuples():
    sid = int(m[m.kic == s.kic].source_id.iloc[0]); o = nss[(nss.source_id == sid) & (nss.solution_type == s.gaia_orbit)].iloc[0]
    r = rvs[rvs.source_id == sid]; mm = mas[mas.source_id == sid]
    d = dict(kic=s.kic, nss_solution_types=';'.join(sorted(nss[nss.source_id == sid].solution_type)), has_rvs_orbit=bool(len(r)),
             orbit_used=s.gaia_orbit, omega_astro_deg=round(o.arg_periastron, 1), omega_astro_err_deg=round(o.arg_periastron_error, 1),
             node_pa_deg=round(o.pos_ascending_node, 1) if pd.notna(o.pos_ascending_node) else np.nan,
             node_pa_from_0_180_boundary_deg=round(min(o.pos_ascending_node % 180, 180 - o.pos_ascending_node % 180), 1) if pd.notna(o.pos_ascending_node) else np.nan,
             m1_msun=round(float(mm.m1.iloc[0]), 2) if len(mm) and pd.notna(mm.m1.iloc[0]) else np.nan,
             m2_min_msun=round(float(mm.m2_lower.iloc[0]), 3) if len(mm) and pd.notna(mm.m2_lower.iloc[0]) else np.nan,
             role_source=s.rv_orbit)
    if len(r):
        r = r.iloc[0]
        d.update(omega_rvs_deg=round(r.arg_periastron, 1), omega_rvs_err_deg=round(r.arg_periastron_error, 1), k1_kms=round(r.semi_amplitude_primary, 2),
                 k1_over_err=round(r.semi_amplitude_primary/r.semi_amplitude_primary_error, 1),
                 lia_period_nsigma=round(abs(r.period - o.period)/o.period_error, 2), lia_ecc_nsigma=round(abs(r.eccentricity - o.eccentricity)/o.eccentricity_error, 2) if pd.notna(o.eccentricity_error) else np.nan)
        d['lia_passes_eq10'] = bool(d['lia_period_nsigma'] < 3 and (not np.isfinite(d['lia_ecc_nsigma']) or d['lia_ecc_nsigma'] < 3))
        dw = (r.arg_periastron - o.arg_periastron + 180) % 360 - 180; d['omega_rvs_minus_astro_deg'] = round(dw, 1)
        d['dw_offset_from_0_or_180_in_sigma'] = round(min(abs(dw), 180 - abs(dw))/np.hypot(r.arg_periastron_error, o.arg_periastron_error), 1)
    d.update(event_conj=s.conj_nearest, role_at_event=getattr(s, f'role_{s.conj_nearest}'))
    rows.append(d)
pd.DataFrame(rows).to_csv(OUT + '/koi5833_omega_convention.csv', index=False)
t = pd.DataFrame(rows); print(f'{len(t)} orbit stars; {t.has_rvs_orbit.sum()} with an RVS orbit; role determined for {(~t.role_at_event.str.startswith("not")).sum()}')
