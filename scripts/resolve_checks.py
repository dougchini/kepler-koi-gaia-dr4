"""Resolve the position matches that match_full.py marked CHECK.  Nothing is fetched here; inputs are saved query results:
gaia_queries/full_match.csv, full_cone_[0-3].csv, check_neighbour_flags.csv (Gaia DR4), other_queries/viz_2mass_<kic>.tsv (2MASS, VizieR)
and other_queries/nea_stellar_ten.csv (the KIC star's own 2MASS name, NASA Exoplanet Archive Kepler stellar table).
Rules:
  another Gaia source within 2.5 arcsec (inside one 4-arcsec Kepler pixel, unresolved by 2MASS and the KIC)
      -> 'blend: bound pair' when the two parallaxes agree within 3 sigma and their tangential velocities within 5 km/s,
         otherwise 'blend: unrelated star'.  The source nearer the KIC position stays the adopted one; which star hosts the event is not known.
  no such neighbour, and the adopted Gaia source carried back to the 2MASS epoch lies within 0.3 arcsec of the KIC star's own
      2MASS source -> 'secure (KIC position offset)'.
  anything else stays 'CHECK'.
Writes gaia_queries/check_resolution.csv.   usage: python3 -I resolve_checks.py <project_dir>"""
import sys, numpy as np, pandas as pd
OUT = sys.argv[1]; Q = OUT + '/gaia_queries'; O = OUT + '/other_queries'
AO = {11465813: (1.77, 282.7)}     # Wang et al. 2015, AO-detection table: companion separation [arcsec], position angle [deg]
m = pd.read_csv(Q + '/full_match.csv', dtype={'source_id': str}); ck = m[m.match_quality == 'CHECK']
cone = pd.concat(pd.read_csv(f'{Q}/full_cone_{i}.csv', dtype={'source_id': str}) for i in range(4)).drop_duplicates('source_id')
nbf = pd.read_csv(Q + '/check_neighbour_flags.csv', dtype={'source_id': str}).set_index('source_id')
tm = pd.read_csv(O + '/nea_stellar_ten.csv').set_index('kepid').tm_designation.str.replace('2MASS J', '', regex=False)
def twomass(kic):
    rows = [l.rstrip('\n').split('\t') for l in open(f'{O}/viz_2mass_{kic}.tsv') if l.strip() and not l.startswith('#')][3:]
    return pd.DataFrame([dict(ra=float(r[1]), dec=float(r[2]), name=r[3].strip(), j=float(r[4]), year=pd.Timestamp(r[12].strip()).year + pd.Timestamp(r[12].strip()).dayofyear/365.25) for r in rows])
rows = []
for s in ck.itertuples():
    cd = np.cos(np.radians(s.dec)); c = cone.copy()
    c['dx'] = (c.ra - s.ra)*cd*3600; c['dy'] = (c.dec - s.dec)*3600; c['sep'] = np.hypot(c.dx, c.dy)
    nb = c[(c.source_id != s.source_id) & (c.sep < 2.5)].sort_values('sep')
    t2 = twomass(s.kic); own = t2[t2.name == tm[s.kic]].iloc[0]; dt = own.year - s.ref_epoch
    sep2m = float(np.hypot((s.ra + s.pmra*dt/3.6e6/cd - own.ra)*cd, s.dec + s.pmdec*dt/3.6e6 - own.dec)*3600)
    kic2m = float(np.hypot((s.kra - own.ra)*cd, s.kdec - own.dec)*3600)
    r = dict(kic=s.kic, resolved_quality='CHECK', neighbour_source_id='', neighbour_sep_arcsec=np.nan, neighbour_dg=np.nan, neighbour_relation='', adopted_flux_share_g=np.nan,
             g_combined_minus_kp=np.nan, neighbour_nss_flag=np.nan, gaia_sep_from_own_2mass_arcsec=round(sep2m, 2), kic_sep_from_own_2mass_arcsec=round(kic2m, 2), match_note='', match_resolution='')
    if len(nb):
        n = nb.iloc[0]; dplx = abs(s.parallax - n.parallax)/np.hypot(s.parallax_error, n.parallax_error)
        dv = 4.74*np.hypot(s.pmra - n.pmra, s.pmdec - n.pmdec)/s.parallax; bound = bool(dplx < 3 and dv < 5)
        dg = n.phot_g_mean_mag - s.phot_g_mean_mag; share = 1/(1 + 10**(-0.4*dg)); gcomb = s.phot_g_mean_mag + 2.5*np.log10(share) - s.kepmag
        pa = float(np.degrees(np.arctan2(n.dx, n.dy)) % 360); f = nbf.loc[n.source_id]; nss = int(f.non_single_star)
        ao = AO.get(s.kic); aot = f' It is the companion Wang et al. 2015 saw with adaptive optics ({ao[0]:.2f} arcsec, PA {ao[1]:.0f} deg).' if ao and abs(n.sep - ao[0]) < 0.2 and abs((pa - ao[1] + 180) % 360 - 180) < 10 else ''
        rel = ('bound pair (parallaxes agree to %.1f sigma, relative motion %.1f km/s; projected separation %.0f au)' % (dplx, dv, n.sep*1000/s.parallax) if bound
               else 'unrelated star (parallax %.2f against %.2f mas, %.0f sigma apart)' % (n.parallax, s.parallax, dplx))
        r.update(resolved_quality='blend: bound pair' if bound else 'blend: unrelated star', neighbour_source_id=n.source_id, neighbour_sep_arcsec=round(float(n.sep), 2), neighbour_dg=round(float(dg), 2),
                 neighbour_relation='bound' if bound else 'unrelated', adopted_flux_share_g=round(float(share), 2), g_combined_minus_kp=round(float(gcomb), 2), neighbour_nss_flag=nss,
                 match_note=f'The KIC star is a blend of two Gaia sources {n.sep:.2f} arcsec apart ({"a bound pair" if bound else "unrelated stars"}); this row describes the one nearer the KIC position, which gives {share*100:.0f}% of the G light, and the event could be on either',
                 match_resolution=(f'Blend. Gaia DR4 {n.source_id} lies {n.sep:.2f} arcsec away at PA {pa:.0f} deg, {abs(dg):.2f} mag {"fainter" if dg > 0 else "brighter"} in G: {rel}.{aot} '
                                   f'Kepler (4 arcsec pixels), 2MASS and the KIC saw one star: the KIC position is {s.sep_kic_epoch_arcsec:.2f} and {np.hypot(n.dx + (s.ra - s.kra)*cd*3600, n.dy + (s.dec - s.kdec)*3600):.2f} arcsec from the two sources. '
                                   f'Summed G minus Kp = {gcomb:+.2f} (adopted source alone {s.dmag_g_minus_kp:+.2f}). The adopted source is the one nearer the KIC position and gives {share*100:.0f}% of the G light; which star hosts the event is not known, '
                                   f'and a transit on either is diluted by the other. Neighbour in Gaia: companion flag {nss} ({"resolved pair only" if nss == 8 else "no orbit, acceleration or eclipsing solution" if nss == 0 else "see flag"}), '
                                   f'single-star RUWE {f.ruwe:.2f}.'))
    elif sep2m < 0.3:
        r.update(resolved_quality='secure (KIC position offset)', match_note=f'Match checked and secure: the KIC coordinate is {kic2m:.1f} arcsec off its own 2MASS source, which the Gaia source matches',
                 match_resolution=(f'Secure. The KIC lists 2MASS J{own["name"]} as this star; that 2MASS source lies {kic2m:.2f} arcsec from the KIC coordinate, and the Gaia source carried back to the 2MASS epoch ({own.year:.1f}) '
                                   f'lies {sep2m:.2f} arcsec from it. No other Gaia source within 2.5 arcsec. The offset is in the KIC coordinate, not a wrong match; G minus Kp = {s.dmag_g_minus_kp:+.2f} is left unexplained.'))
    rows.append(r)
t = pd.DataFrame(rows); t.to_csv(Q + '/check_resolution.csv', index=False); print(t.to_csv(index=False), end='')
