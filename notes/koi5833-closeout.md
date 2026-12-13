# KOI-5833.01 (KIC 10850327): close-out

Stage 2, 6 December 2026. Numbers and one-line conclusions, each with its source. Files named here are in the repo.

## Item 1. Periastron angle (front or behind)

Sources: Gaia DR4 documentation, nss_two_body_orbit data model
(https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html,
saved as gaia_queries/doc_pages/dm_nss_two_body_orbit.{html,txt}); rvs_two_body_orbit data model
(.../GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_two_body_orbit.html, saved as dm_rvs_two_body_orbit);
astrometric binary models, Chapter 11 (.../GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html,
saved as cu4nss_astrobin_models); Bashi et al. 2026, the LIA paper the rvs page cites (arXiv 2612.02782, Sect. 2, saved as
other_queries/arxiv_2612.02782v1.pdf). Table: koi5833_omega_convention.csv (scripts/koi5833_omega_check.py).

- nss_two_body_orbit, whose orbit: the photocentre about the barycentre (Campbell elements a0, i, omega, Omega "of the orbit
  described by the photocentre"; Chapter 11 and the semi_major_axis entry).
- nss_two_body_orbit, zero point of arg_periastron: the ascending node (objects receding) when a spectroscopic orbit is
  established; otherwise "the node whose position angle is between 0 and 180 degrees". So an astrometry-only solution
  (Orbital) leaves omega and Omega uncertain by 180 deg. Source: arg_periastron and pos_ascending_node entries, dm_nss_two_body_orbit.
- rvs_two_body_orbit, whose orbit: the primary (K1, "first component"). P, t_periastron, e, i and omega are copied from a
  preliminary NSS astrometric solution, not fitted to velocities. Source: rvs page intro.
- rvs_two_body_orbit, node: LIA fits K1 with either sign "because astrometry alone does not distinguish the ascending from the
  descending node", then publishes |K1| "and adjust[s] omega accordingly". So the published omega is the primary's, counted from
  the true ascending node. Source: Bashi et al. 2026, Sect. 2.
- KIC 10850327 (Gaia DR4 2131133948754549376) has: nss_two_body_orbit Orbital (one row), rvs_two_body_orbit (one row),
  nss_masses (m2 >= 0.198, m1 1.07). No SB1, AstroSpectroSB1, multiple-orbit, acceleration or exoplanet-candidate row.
  Source: gaia_queries/full_*.csv.
- Code against documentation: orbit_geometry.py takes omega as the primary's from the receding node (A: nu + omega = 90 deg,
  star farthest, companion in front), trusts it as published only for AstroSpectroSB1, and otherwise fixes the node by comparing
  with the RVS or SB1 omega (within 45 deg: as published; beyond 135 deg: swapped). This matches the documented convention.
  The APOGEE fit for KIC 3230491 (scripts/apogee_rv_period.py) uses the same convention (v = g + K cos(nu + omega), K > 0).
- Photocentre against primary: the photocentre moves with the primary when the companion's share of the light is below its
  share of the mass, true for any main-sequence companion lighter than the primary. No role in the table rests on a near-equal
  pair (KIC 3346436 has no velocity orbit and is undetermined).
- Nothing flips. Roles stand for the 8 stars where they are given; 11 stay undetermined.
- KIC 10850327: omega astro 22.8 +/- 10.2, omega RVS 221.7 +/- 6.8, difference -161 deg (1.5 sigma from 180), so the
  event conjunction A is "companion behind", as before. The LIA row passes Bashi et al.'s consistency cut
  (period 0.23 sigma, eccentricity 2.29 sigma from the final NSS orbit; cut is 3).
- Weak point: the node rests on the sign of K1, and K1 = 4.76 +/- 2.28 km/s is only 2.1 sigma. If that sign is wrong, the dips at
  A become a grazing eclipse with the companion in front. The same applies to KIC 5359568 (K1 2.3 sigma). The others with
  velocity-based roles have K1 >= 3.2 sigma (4754691 4.0, 6145201 3.2, 5652983 8.1, 9388752 7.0; 8168680 is AstroSpectroSB1, 5.9).
  Source: koi5833_omega_convention.csv.
- Conclusion: the convention in orbit_geometry.py matches the Gaia DR4 documentation; "behind" for KOI-5833.01 holds, but at the
  2.1-sigma confidence of the velocity amplitude's sign, so the light-curve shape (Item 3) is needed to back it.

## Item 2. Catalogue status of KOI-5833.01

Table: koi5833_catalogue_status.csv, 113 rows (scripts/koi5833_catalogue_status.py).

(a) Lissauer et al. 2023 (PSJ 5, 2024; arXiv 2311.00238v2, Table 1 = the full machine-readable table from the arXiv source,
saved as other_queries/lissauer23/Table_1.txt; the 152 MB source was fetched in four byte ranges, only Table_1.txt and the
TeX kept).
- KOI-5833.01: Status PPPP = planet candidate in Lissauer 2023, DR25supp, DR25 and DR24. Not mentioned in the paper's text.
- Their fit: P 440.17162 +/- 0.00634 d, depth 786 +/- 37 ppm, Rp/R* 0.0325, b 0.956 (+0.014 -0.013), T14 12.09 +/- 0.77 h,
  T(1.5-3.5) 8.57 h, S/N 38.0, MES 25.6, TTV flag t0-1 (no TTVs modelled or found), Rp 5.17 R_earth, R* 1.45, M* 1.07, Teff 5994.
- Conclusion: still a planet candidate in the most recent Kepler catalogue; no flag of any kind.

(b) NASA Exoplanet Archive, Kepler Certified False Positive table: NOT retrieved.
- It is not in TAP_SCHEMA (45 tables listed; other_queries/nea_tap_schema_tables.csv); no TAP column starts with "fpwg"
  (other_queries/nea_tap_schema_fpwg_columns.csv, 0 rows); TAP answers "Table 'fpwg' is not available for querying";
  the legacy API rejects "fpwg" (other_queries/nea_fpwg_test.csv, from the 113-star run); the bulk download page has no file
  for it (other_queries/nea_bulk_data_download.html).
- Its only route is the interactive viewer, https://exoplanetarchive.ipac.caltech.edu/cgi-bin/TblView/nph-tblView?app=ExoTbls&config=fpwg
  (column definitions: https://exoplanetarchive.ipac.caltech.edu/docs/API_fpwg_columns.html, saved as other_queries/nea_doc_fpwg_columns.html;
  disposition column fpwg_disp_status: certified FP, certified FA, not examined, pending, possible planet).
  Scripting the viewer's session workspace was refused by this session's permission check, so I stopped there.
- To do by hand: open the viewer, filter kepid = 10850327, record fpwg_disp_status; or export the table and add it to other_queries/.
- Done by hand, 6 December (Doug, in the browser): KepID 10850327, K05833.01, period 440.17, High Level Disposition NOT EXAMINED, every
  flag column blank. The false-positive working group never examined it.
- Indirect evidence only: DR25 and the cumulative table (last updated 2018) still say CANDIDATE with all four FP flags 0.

(c) DR25 and DR25 supplemental KOI tables (TAP q1_q17_dr25_koi, q1_q17_dr25_sup_koi;
other_queries/nea_dr25_koi_10850327.csv, nea_dr25_sup_koi_10850327.csv).
- DR25: CANDIDATE (pdisposition CANDIDATE), score 0.94, FP flags nt/ss/co/ec 0/0/0/0, comment NO_COMMENT, 3 transits,
  depth 783.5 +/- 33.7 ppm, duration 12.22 +/- 0.70 h, impact 0.956 +/- 0.012, MES 25.6, SNR 38.0, vetted 2017-08-31.
- DR25 supplemental: CANDIDATE, FP flags 0/0/0/0, no score, vetted 2018-08-16 (the row the cumulative table carries).
- Conclusion: every NASA table that could be read calls KOI-5833.01 a clean candidate.

All 113 stars (koi5833_catalogue_status.csv):
- In Lissauer 2023: 79 stars, 114 KOIs (97 P, 13 F, 4 S/R/M); 42 of the KOIs are new there (status PNNN, KOI 8007 and 83xx).
- Reclassified by Lissauer against DR25supp: 4 KOIs on 4 stars, none to F: KOI-1032.01 (KIC 2162635) R, KOI-1096.01
  (KIC 3230491) R = radius too large, KOI-422.01 (KIC 9214713) R, KOI-8007.01 (KIC 10403228) S = S/N < 7.1.
- In DR25: 30 stars; DR25 supplemental: 47 stars. KIC 5951458 and 10683701 have no KOI in any of the three.

## Item 3. The three dips

Script scripts/koi5833_dips.py; tables koi5833_dip_fits.csv (per event), koi5833_dip_tests.csv (joint fits and tests),
koi5833_dip_baseline_scan.csv. Data: lightcurves/10850327/ (Kepler long cadence), +-1.5 d around each event, quadratic baseline
per event fitted with the model, models integrated over the 29.4-min cadence. Errors: emcee, 16th-84th percentiles.

Per event (PDCSAP; trapezoid / limb-darkened transit, quadratic LD u1 0.3054, u2 0.3006 from Lissauer+23):
- 470.34 (Q5): depth 873 +83/-68 ppm, T14 15.0 +1.1/-1.2 h, ingress fraction 0.40 +0.05/-0.06 (95% upper 0.48);
  LD fit 876 +56/-52 ppm, grazing (k 0.20, b 1.17). Noise 157 ppm per cadence, red-noise factor 1.40.
- 910.53 (Q10): 777 +49/-45 ppm, T14 11.4 +0.7/-0.6 h, ingress 0.28 +0.05/-0.04 (95% upper 0.37); LD 812 +63/-62 ppm (k 0.034, b 0.97).
- 1350.69 (Q14): 688 +40/-37 ppm, T14 11.4 +0.7/-0.7 h, ingress 0.25 +0.04/-0.04 (95% upper 0.31); LD 692 +40/-42 ppm (k 0.028, b 0.89).
- All three together, one shape: 743 ppm, T14 11.65 h, ingress fraction 0.270 +0.025/-0.021 (95% upper 0.31; none of the
  samples above 0.45). Flat-bottomed, not V-shaped.

Do depth and duration change? (joint trapezoid, per-event t0 and baseline)
- Shared depth, T14 and ingress against free depth and T14: delta chi2 5.84 for 4 parameters, p = 0.21 (p = 0.40 with
  red-noise-inflated errors). Depth alone: delta chi2 3.38, p = 0.19. Duration alone: 3.08, p = 0.21.
- Conclusion: no significant change. The depths are consistent with one value, 743 ppm.
- The earlier rise (646, 795, 1,066 ppm; orbit_geometry.csv, conj_windows.csv) comes from the baseline: a straight-line baseline
  over +-3 d gives 569, 782, 1,113 ppm, but a quadratic or cubic baseline gives 700-820 ppm for every event at every window
  from +-1 to +-3 d, with no trend (koi5833_dip_baseline_scan.csv). Event 1 sits on a curved stretch of light curve.
- The earlier widths (7.4, 7.8, 9.8 h) were full widths at half depth from kepler_lc.measure; T14 (first to last contact) is
  about 11.5 h (15 h for event 1, less well constrained). DR25 gives 12.2 +/- 0.7 h, Lissauer+23 12.1 +/- 0.8 h.

Instrumental checks (FITS headers; koi5833_dip_fits.csv):
- 470.34: Q5, season 3, channel 34 (module 11, output 2), CROWDSAP 0.9957, FLFRCSAP 0.9143.
- 910.53: Q10, season 0, channel 78 (module 23, output 2), CROWDSAP 0.9915, FLFRCSAP 0.9607.
- 1350.69: Q14, season 0, channel 78, CROWDSAP 0.9897, FLFRCSAP 0.9689.
- No rolling-band flags on any cadence within 0.4 d of an event.
- SAP trapezoid depths: 835, 760, 690 ppm; divided by CROWDSAP: 839, 767, 697 ppm, against PDCSAP 879, 777, 688. SAP and
  PDCSAP agree within errors. Crowding is under 1.1% in every quarter, so it cannot change a depth by tens of per cent.
- Conclusion: no instrumental cause found. Two of the three events share a channel; the depths do not need one.

Front or behind (joint fits, one shape for all three events; companion radius at least Gaia's minimum, k >= 0.159 = 0.23/1.45):
- Shape only (crossing speed free): behind (companion hidden, uniform disc) beats a grazing companion in front by delta chi2
  11.3 for one extra parameter (12.5 with red noise), p = 8e-4 (about 3.4 sigma), delta BIC 5.2 to 6.4. The grazing front fit
  also needs a crossing 3.2 times slower than Gaia's orbit allows (a/R1 68 against 219).
- At Gaia's speed (a/R1 219 = 177.5 x (1 + e sin w)/sqrt(1 - e^2), from Gaia's e 0.378 and omega 22.8): a grazing front chord
  is far too short; delta chi2 627 (550 with red noise) against behind. Behind at Gaia's speed fits as well as a free trapezoid
  (chi2 394.3 against 391.2, same number of parameters; best b 0.83, hidden-companion depth 773 ppm).
- The speed at the event depends only on where the companion is in its orbit (fixed by the timing), not on which node is
  ascending, so this test does not rest on the 2.1-sigma K1 sign of Item 1.
- Conclusion: the shape favours the companion passing behind the star: moderately on shape alone (about 3.4 sigma), and
  decisively once Gaia's crossing speed is used. Assumes R1 = 1.45 Rsun (Berger+ 2020) and Gaia's P, e and omega; rescuing
  "in front" needs the speed wrong by a factor of 3.

## Item 4. Mullally et al. 2016 false-alarm score

Sources: Mullally et al. 2016, PASP 128, 074502, "Identifying False Alarms in the Kepler Planet Candidate Catalog"
(arXiv 1602.03204, Sect. 2 and the Table 1 caption; saved as other_queries/arxiv_1602.03204v1.pdf); VizieR J/PASP/128/G4502
table1 from the Harvard mirror (other_queries/viz_mullally16_falsealarm.tsv). The cached ReadMe
(other_queries/viz_mullally16_ReadMe.txt) is only a redirect page, so the paper was used instead.

- What the score is: their code ("Marshall") fits each single event in PDCSAP flux with a transit model and with artifact
  models (a parabola; a parabola with a step down at ingress or a step up at egress; a parabola plus a sudden pixel
  sensitivity dropout). Score = BIC(transit) - BIC(best artifact model). Negative favours the transit shape; an event fails at
  score >= +10. The table gives, per KOI, the score of the 3rd-strongest event, i.e. how close the KOI is to failing.
- KOI-5833.01 (table row 227): 3 transits, P 440.164 +/- 0.005 d, R 3.35 R_earth, score -73. Even its weakest event prefers
  a transit shape over every artifact model by 73 BIC units (threshold +10). It passes.
- In context: 314 KOIs in the table, 25 above +10; median -23.5; 42% have a score below -73.
- What it does not say: the score is not a probability of being a planet. The paper notes that strong scores can still come
  from non-planetary signals such as a diluted eclipsing binary. It rules out an instrumental artifact, not a stellar eclipse.
- Conclusion: -73 means the three dips are real astrophysical events, not artifacts. It says nothing about planet or star.

## Item 5. Independent velocities (APOGEE DR17, LAMOST DR11)

Source: one VizieR request to the Harvard mirror (scripts/koi5833_rv_query.sh; saved as other_queries/viz_rv_orbit19.tsv):
APOGEE DR17 visits III/286/allvis and LAMOST DR11 (Luo+ 2026, V/162: dr11sl, dr11ml, dr11al low resolution; dr11sm medium
resolution). The mirror takes no list of cone centres, so the request ORs 19 boxes of +-5 arcsec; rows are kept within 3 arcsec of a
KIC position. Also a 5-arcsec cone on KIC 10850327 in all V/162 tables (other_queries/viz_lamost11_10850327.tsv).
Tables: koi5833_rv_search.csv (19 stars x 3 catalogues), koi5833_rv_vs_gaia.csv (scripts/koi5833_rv_search.py).

- APOGEE DR17: 4 of 19 stars. KIC 3230491 20 visits over 1,363 d (already used); 5359568 2 visits over 1 d; 5652983 1; 9388752 1.
- LAMOST DR11 low resolution: 12 of 19 stars, 1-5 spectra each, errors 2-16 km/s. Several epochs: 10850327 (5 over 3,159 d),
  9822143 (3 over 375 d, scatter 10.4 km/s against 6.4 km/s errors), 8426957 (2 over 1,358 d), 10683701 (2 over 747 d),
  9388752 (2 over 522 d).
- LAMOST DR11 medium resolution: 1 star, KIC 5951458, 5 spectra over 7 d (scatter 0.56 km/s).
- No velocities in either survey for 5 stars: 5536555, 6145201, 7947784, 9306307, 10724544 (14 of 19 have at least one).
  KIC 10850327 is not in APOGEE DR17 and has no LAMOST medium-resolution spectra.

KIC 10850327 against Gaia's velocity orbit (rvs_two_body_orbit: gamma 14.91 +/- 2.27, K1 4.76 +/- 2.28 km/s, P 440.8, e 0.51, omega 221.7):
- LAMOST low resolution, 5 spectra: 11.96 +/- 3.74 (2014-09-18), 8.32 +/- 3.56 (2015-05-20), 17.14 +/- 3.67 and 15.56 +/- 3.91
  (2015-05-30, same night), 11.00 +/- 5.05 km/s (2023-05-13). Mean 12.86 km/s, scatter 3.55 km/s, the size of the errors.
- Gaia's orbit predicts an orbital swing of only -4.8 to +2.9 km/s at these dates (predictions 10.1 to 17.8 km/s).
- Constant velocity: chi2 3.66 for 4 dof. Gaia's orbit plus a free zero-point offset (LAMOST lower by 3.2 km/s): chi2 4.41 for
  4 dof. K1 free (Gaia's shape): 1.6 +/- 3.2 km/s, consistent with Gaia's 4.8 +/- 2.3 (0.8 sigma) and with zero.
- Conclusion: LAMOST agrees with Gaia's systemic velocity within errors but is too imprecise (3.6-5.1 km/s per spectrum against
  a 4.8 km/s amplitude) to confirm the velocity orbit or to fix the sign of K1 (Item 1's weak point). A velocity curve good to
  about 1 km/s at a few phases would settle both.

## Item 6. Review chat's independent check (6 December)

Record: notes/koi5833_review.ipynb (every cell with its output) and notes/koi5833_review_fig.png. Run with Claude Science on a clone of
this branch at 1e1ac77, with the review's own code: own quality mask (also drops cosmic-ray-flagged cadences), own trapezoid and eclipse
models, no batman or emcee, errors from chi-square profiles. Items 1 and 3 were recomputed; Items 2, 4 and 5 were not rechecked.
scripts/koi5833_dips.py was not rerun.

Confirmed
- Per dip (trapezoid): 850, 766, 680 ppm; T14 15.0, 11.1, 11.1 h; ingress fraction 0.40, 0.26, 0.24.
- One shape: 731 ppm, T14 11.5 h, ingress fraction 0.26 (1-sigma 0.24-0.28); V shape rejected by delta chi2 38.
- No change of depth or duration: delta chi2 5.25 for 4 parameters, p = 0.26 (p = 0.48 with red noise; 0.19-0.67 for windows of
  +-1 to +-3 d with quadratic or cubic baselines; 0.65 with SAP). A straight-line baseline over +-3 d creates the false rise.
- Item 1: the quoted definitions are in the saved Gaia pages and in Bashi et al. 2026, Sect. 2; the code matches them.
- The sky speed at the dips is the same for both node choices (computed for both: 1.2378 x 2 pi a/P); only front and behind swap.
- Timing: conjunction A is 8 d before the dips (16-84%: 23 before to 7 after), carried with Kepler's period; A to B 315 d (299-331).
- Behind against a grazing companion in front, shape only: delta chi2 13.4; the graze needs 0.98 R1/d against Gaia's 3.13.
- At Gaia's speed: behind chi2 340.8 (free trapezoid 336.6, 419 points); graze in front 967.6, delta chi2 627. Over the speed range
  2.56-4.35 R1/d (Gaia's errors on e, omega, P; M1 1.07 +- 0.09; M2 0.20-0.40; R1 1.45 +- 0.10) the graze fails by at least 533.

New
- A planet-sized body in front fits as well as "behind" when the speed is free (338.1 against 337.1). At Gaia's speed it is worse by
  delta chi2 20 (9-23 over the speed range; 13 with red noise): the ingress is too slow for a small body. The case against a planet
  therefore rests on Gaia's orbit, not on shape alone.
- Radius of the hidden body from the ingress, with Gaia's speed as a prior (3.29 +- 0.34 R1/d): 0.20 Rsun (0.12-0.33 at delta chi2 4).
  Gaia's minimum-mass main-sequence companion: 0.23 Rsun. A point-like source: delta chi2 34 worse.
- A fourth dip, not in conj_windows.csv: BKJD 1201.40 (Q13), 290 +- 35 ppm, T14 10-12 h, 7.5 sigma, in SAP and PDCSAP; the only dip
  above 6 sigma in the light curve besides the three events (6-h V template, 1,021 d searched). It lies in the third B window
  (1.5 sigma early). It is not the companion: two orbits earlier (BKJD 321.06, Q3) the same shape gives 38 +- 45 ppm (repeat excluded
  at 5.6 sigma; one orbit earlier is in the Q8 gap); a sudden drop with exponential recovery (490 ppm, 7.8 h) fits better than a
  symmetric trapezoid by delta chi2 6.8 with one parameter fewer; a graze by the companion at B's speed is worse than the trapezoid by 18.
- conj_windows.py missed it because it reports dips at 6 sigma or more of its box noise (429 ppm for a 0.4-day box on this star), as
  its docstring says, while the table's label read "no dip (3-sigma limit 215 ppm)". Label corrected in this commit; no threshold
  changed; conj_windows.csv differs only in that label (10 rows), dips_found.csv not at all.
- Limits at B from local fits: 3 sigma about 180 ppm for a 6-h V-shaped graze, 90 ppm for a 0.4-day box; usable data over 86% and 95%
  of the timing prior in the first and third windows, 9% in the second.
- Impact parameters: b_A 1.02 and b_B 1.37 in orbit_geometry.csv are at Gaia's nominal inclination (89.56 +- 1.86 deg), which allows
  b_A from 0 to about 5. Only the ratio b_B/b_A = (1 + e sin w)/(1 - e sin w) = 1.34 (16-84%: 1.17-1.53) is fixed by Gaia. The light
  curve gives b_A 0.80-0.85.
- "Behind" at A against no dip at B: the best behind fit (k 0.159, b_A 0.83) puts the companion grazing the star at B (about 1,500 ppm
  for 7 h), which is not seen. Requiring a graze under 180 ppm costs delta chi2 5.6 with k >= 0.159 (b_A 0.85), 0.3 with k free
  (k 0.12); nothing at ratio 1.53 or at the RVS table's elements (ratio 2.04); 9-15 at ratio 1.17. Consistent; mildly prefers the
  upper half of Gaia's e sin w range.
- orbit_geometry.py takes M1 = 0.98 Msun for this star; Gaia's nss_masses and Lissauer+ 2023 give 1.07. Speed +2.5%; nothing changes.
  Not rerun.
- NASA overview page (6 December): the DR25 planet fit has a/R* = 107 +- 27, against about 180 for a circular 440-day orbit round
  this star: the same slow crossing, in NASA's own fit.
- Conclusion: Items 1 and 3 hold. A companion star grazing in front is excluded decisively; a compact body in front at about
  3-4 sigma from the light curve plus 2.1 sigma from the K1 sign.
