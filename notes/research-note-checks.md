# Research Note checks

Numbers only. Checks 1 to 3: 9 December 2026 (branch claude/compassionate-planck-hx94qb); queries, raw results and the
script are in notes/rn_checks/. Checks 4 and 5: 10 December 2026 (branch claude/tender-einstein-v2wta3); script
scripts/wd_check.py. No existing file was changed by either.

## Check 1. Gaia DR3 counterparts and DR3 non-single-star tables

Method: DR4 positions (epoch 2017.5) moved to DR3's epoch 2016.0 with the DR4 proper motions, then a 10-arcsec cone in
gaiadr3.gaia_source (Gaia archive asynchronous TAP, gea.esac.esa.int). The counterpart was taken by position, not by ID.
Files: rn_checks/dr3_cone10.{adql,csv}; script rn_checks/gaq3.sh.

| KIC | DR4 source_id | DR3 counterpart (by position) | separation | DR3 G | DR3 RUWE | DR3 non_single_star | DR3 RV (km/s) |
|---|---|---|---|---|---|---|---|
| 10850327 | 2131133948754549376 | 2131133948754549376 | 0.08 mas | 12.955 | 1.245 | 0 | 16.35 +/- 1.96 (22 transits) |
| 9958387 | 2128520920714120192 | 2128520920714120192 | 0.19 mas | 13.405 | 1.222 | 0 | 2.35 +/- 2.80 (19 transits) |

- The source IDs are unchanged from DR3 to DR4; that was found from the positions, not assumed.
- Other DR3 sources within 10 arcsec: KIC 10850327 has two, both 6.91 arcsec away (2131133944456176128, G 17.14;
  2131133948751866752, G 20.04). KIC 9958387 has none.
- Rows found in the DR3 non-single-star tables, queried for all four source IDs above:
  - gaiadr3.nss_two_body_orbit: 0
  - gaiadr3.nss_acceleration_astro: 0
  - gaiadr3.nss_non_linear_spectro: 0
  - gaiadr3.nss_vim_fl: 0
  - also gaiadr3.binary_masses: 0, and gaiadr3.vari_eclipsing_binary: 0
- **Neither star has any DR3 non-single-star solution**, so there is no solution type, period or eccentricity to report.
  gaia_source.non_single_star = 0 for both.
- Positive control: the same query by source_id on nss_two_body_orbit returns the row for a known DR3 orbit
  (4529668296454482304, AstroSpectroSB1, P 438.32 d). Files: rn_checks/dr3_control_*.csv.

## Check 2. APOGEE DR17 binary value-added catalogues (KIC 9958387)

- APOGEE_ID: **2M19390184+4649520** (VizieR III/286/catalog, 0.24 arcsec from the Gaia position; apo25m, field
  K10_079+12, 21 visits, S/N 267, mean HRV 7.10 km/s, scatter 6.72 km/s). File: rn_checks/viz_apogee17_9958387.tsv.
- **The DR17 VAC files could not be reached.** This environment's network proxy refused data.sdss.org (HTTP 403 on
  CONNECT), which serves both files (dr17/apogee/vac/...). The other SDSS hosts were refused the same way: mirror.sdss.org,
  data.sdss5.org, dr17.sdss.org, skyserver.sdss.org, www.sdss.org, www.sdss4.org. Log: rn_checks/sdss_probe.txt.
  So the apJoker-metadata and sb2s files themselves were **not checked**.
- Secondary source only (not the VAC files): the published VizieR copy of the SB2 catalogue, Kounkel et al. 2021,
  J/AJ/162/184 (tables table1, table3, dr17samp, tablea1). KIC 9958387 is **not listed** in any of the four, by ID or by
  a 5-arcsec cone. Positive control: that table's first star (2M13030323+4232237) is found both ways.
- No VizieR copy of The Joker catalogue was found (the DR16 paper's ID, J/ApJ/895/2, is not in VizieR). No Joker period
  to report.
- Also checked: Canas et al. 2023 (J/ApJS/265/50) lists the star among the APOGEE-KOI targets (21 visits, 1,861 d), but
  not in its table of 28 KOI hosts with companions.
- Reproduce: rn_checks/vizier_sdss_queries.sh.
- To finish this check, allow data.sdss.org in the environment's network settings and look up 2M19390184+4649520 in the
  two VAC files.

## Check 3. White dwarf in front of KOI-5833: occultation minus self-lensing

Inputs: R* = 1.4876 Rsun, M1 = 1.10 Msun, P = 440.17 d, observed dip 731 ppm. Script rn_checks/wd_selflens.py;
table rn_checks/wd_selflens.csv (all columns).

- Cold white-dwarf radius from **Eggleton's zero-temperature mass-radius relation** (as given in Verbunt & Rappaport 1988,
  ApJ 332, 193, eq. 5; mu_e = 2):
  R/Rsun = 0.0114 [(M/Mch)^(-2/3) - (M/Mch)^(2/3)]^(1/2) [1 + 3.5 (M/Mp)^(-2/3) + (Mp/M)^(-1)]^(-2/3),
  Mch = 1.44 Msun, Mp = 0.00057 Msun. Nauenberg 1972 is listed in the CSV as a check (radii 1-3% larger).
- Signal (uniform stellar disc, lens well inside the disc; Agol 2003): net dip = R_wd^2/R*^2 - 2 R_E^2/R*^2, with
  R_E^2 = 4 G M_wd d / c^2 (the exact centred-lens form is used; it differs from the 2 R_E^2/R*^2 approximation by at most about 1 ppm).
  Positive = dimming, negative = net brightening. Limb darkening multiplies both terms by the same factor, so it changes
  neither the sign nor the radius ratio.
- Separation d: circular orbit, d = a from Kepler's third law with M1 + M_wd (the inputs given). The CSV also has the case
  for Gaia's eccentric orbit (e 0.378, omega 22.8 deg; conjunction at the dips, d = 0.7476 a).

Circular orbit (d = a):

| M_wd (Msun) | a (AU) | R_cold (Rsun) | R_cold (R_earth) | R_E (Rsun) | lensing (ppm) | occultation, cold (ppm) | **net, cold (ppm)** | R needed for 731 ppm (Rsun) | (R_earth) | needed / cold |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.20 | 1.2359 | 0.02023 | 2.21 | 0.02124 | 407.8 | 184.9 | **-222.8** | 0.0502 | 5.48 | 2.48 |
| 0.25 | 1.2516 | 0.01865 | 2.03 | 0.02390 | 516.1 | 157.0 | **-359.1** | 0.0525 | 5.73 | 2.82 |
| 0.30 | 1.2668 | 0.01737 | 1.89 | 0.02634 | 626.9 | 136.2 | **-490.7** | 0.0548 | 5.98 | 3.16 |
| 0.35 | 1.2818 | 0.01629 | 1.78 | 0.02862 | 739.9 | 119.7 | **-620.2** | 0.0571 | 6.22 | 3.50 |
| 0.40 | 1.2963 | 0.01534 | 1.67 | 0.03077 | 855.2 | 106.2 | **-749.0** | 0.0593 | 6.46 | 3.86 |
| 0.45 | 1.3106 | 0.01451 | 1.58 | 0.03281 | 972.6 | 94.9 | **-877.7** | 0.0614 | 6.70 | 4.23 |
| 0.50 | 1.3245 | 0.01374 | 1.50 | 0.03477 | 1092.1 | 85.1 | **-1007.0** | 0.0635 | 6.93 | 4.62 |
| 0.55 | 1.3382 | 0.01304 | 1.42 | 0.03666 | 1213.6 | 76.5 | **-1137.1** | 0.0656 | 7.16 | 5.03 |
| 0.60 | 1.3515 | 0.01238 | 1.35 | 0.03848 | 1337.1 | 68.8 | **-1268.3** | 0.0677 | 7.38 | 5.46 |

Gaia eccentric case (d = 0.7476 a), same masses 0.20 to 0.60 Msun:
- lensing 304.9, 385.9, 468.7, 553.2, 639.4, 727.2, 816.6, 907.4, 999.8 ppm
- net, cold radius: -119.9, -228.8, -332.5, -433.4, -533.1, -632.2, -731.4, -830.8, -930.8 ppm
- radius needed for 731 ppm: 0.0479, 0.0497, 0.0515, 0.0533, 0.0551, 0.0568, 0.0585, 0.0602, 0.0619 Rsun
  (2.37, 2.67, 2.97, 3.27, 3.59, 3.92, 4.26, 4.62, 5.00 times the cold radius)

## Check 4. Hot white dwarf in front of KOI-5833 (KIC 10850327): its own eclipse at the other conjunction

Inputs (notes/koi5833-closeout.md, Item 6, and notes/koi5833_review.ipynb): R1 1.45 Rsun, M1 1.07 Msun, Teff1 5994 K, P 440.17 d;
Gaia e 0.3777 +- 0.0598, omega 22.76 +- 10.19 deg; quadratic LD u1 0.3054, u2 0.3006; one-shape dip 731 ppm; small body in
front at Gaia's speed: k 0.0270, b_A 0.797 (speed free: k 0.0317, b_A 0.954). Limits at the other conjunction (B), 3 sigma:
90 ppm for a 0.4-day box, 180 ppm for a 6-h V-shaped graze.

Method: the white dwarf's radius is set so that occultation minus self-lensing gives 731 ppm at b_A 0.797:
R_wd^2 = k_eff^2 R1^2 + 2 R_E^2. Here k_eff = 0.0273 (731 ppm / LD factor 0.981), and R_E = sqrt(4 G M_wd d / c^2) with d = r_A = 0.748 a.
The eclipse depth at B is full occultation, (R_wd/R1)^2 x band ratio / (1 + same). Both bodies are blackbodies. The Kepler band
is a 423-897 nm top-hat, photon-weighted. The official Kepler response (keplergo.github.io) and a package that bundles it could
not be fetched here. As a check: Gaia DR3 G clipped to 420-900 nm, and full Gaia G, both from the passband bundled in PyAstronomy.
These move every threshold by 30-40 K. Script: scripts/wd_check.py (prints every number in this check).

Radius needed for the 731 ppm dip:

| M_wd (Msun) | a (AU) | R_E (Rsun) | lensing at A (ppm) | R_wd with lensing (Rsun / R_earth) | zero-T white dwarf (Rsun) |
|---|---|---|---|---|---|
| 0.2 | 1.226 | 0.0183 | 313 | 0.0473 / 5.16 | 0.0208 |
| 0.3 | 1.258 | 0.0227 | 481 | 0.0510 / 5.56 | 0.0177 |
| 0.4 | 1.288 | 0.0265 | 656 | 0.0545 / 5.95 | 0.0155 |
| 0.5 | 1.316 | 0.0300 | 839 | 0.0580 / 6.33 | 0.0139 |
| 0.6 | 1.344 | 0.0332 | 1028 | 0.0614 / 6.70 | 0.0124 |

Without lensing, the radius is 0.0396 Rsun (4.32 R_earth) at every mass. Zero-temperature radius: Nauenberg 1972.

- Why check 3 (0.0502-0.0677 Rsun) and check 4 (0.047-0.061 Rsun) differ: check 3's table assumes a circular orbit (d = a);
  check 4 uses Gaia's eccentric orbit, where the dips come at d = 0.748 a, so the lensing to be cancelled is 25% smaller. At
  that separation check 3's own eccentric case gives 0.0479-0.0619 Rsun, within 1.3% of check 4. The rest is from R* (1.4876
  against 1.45 Rsun), M1 (1.10 against 1.07) and check 4's limb-darkening factor (0.981).
- Ratio to the cold radius (Eggleton zero-temperature, as in check 3), 0.2 to 0.6 Msun: check 3, 2.48 to 5.46. Check 4: 2.34 to
  4.96 (2.34, 2.93, 3.55, 4.22, 4.96 at 0.2, 0.3, 0.4, 0.5, 0.6 Msun).

Eclipse depth at B (ppm), with lensing, top-hat band, T_wd 4,000 to 20,000 K in steps of 1,000 K:

- 0.2: 167 497 1067 1881 2921 4159 5565 7113 8777 10538 12378 14284 16245 18251 20293 22366 24464
- 0.3: 194 578 1239 2184 3390 4827 6457 8250 10178 12216 14346 16550 18816 21132 23489 25880 28298
- 0.4: 222 661 1418 2499 3880 5522 7386 9434 11635 13961 16390 18902 21483 24119 26800 29518 32265
- 0.5: 251 748 1604 2827 4387 6243 8348 10661 13144 15767 18503 21333 24237 27202 30216 33268 36351
- 0.6: 281 838 1797 3165 4912 6988 9342 11927 14701 17628 20682 23836 27072 30373 33725 37119 40543
- No lensing (any mass): 117 348 748 1318 2048 2917 3905 4993 6164 7404 8702 10048 11434 12854 14301 15772 17262

Coolest white dwarf still above the limit (top-hat band; Gaia G versions 30-40 K hotter):

| M_wd (Msun) | > 90 ppm, with lensing | > 180 ppm, with lensing | > 90 ppm, no lensing | > 180 ppm, no lensing |
|---|---|---|---|---|
| 0.2 | 3,580 K | 4,060 K | 3,820 K | 4,350 K |
| 0.3 | 3,490 K | 3,950 K | 3,820 K | 4,350 K |
| 0.4 | 3,420 K | 3,850 K | 3,820 K | 4,350 K |
| 0.5 | 3,350 K | 3,770 K | 3,820 K | 4,350 K |
| 0.6 | 3,290 K | 3,690 K | 3,820 K | 4,350 K |

Within the 4,000-20,000 K grid, every case exceeds 90 ppm. Every case also exceeds 180 ppm except these, at 4,000 K: 0.2 Msun with
lensing (167 ppm) and all masses without lensing (117 ppm).

Conjunction and geometry:
- Right conjunction: yes. With the white dwarf in front at the dips (A), its own eclipse comes at the other conjunction, B, where the
  limits were measured. The A-to-B interval (315 d, 299-331) depends only on e and omega, not on which node is ascending, so the
  windows are unchanged.
- Whether it is eclipsed at B: b_B/b_A = (1 + e sin w)/(1 - e sin w) = 1.342 (16-84%: 1.171-1.529).
  - With b_A 0.797, b_B is 1.070 (0.934-1.218). At Gaia's nominal elements the white dwarf (k 0.027-0.042) misses the star at B, so
    there is no eclipse.
  - Any eclipse needs a ratio below 1.29-1.31; a full one needs a ratio below 1.20-1.22. Probability from Gaia's errors on e and
    omega (independent normals): 0.40-0.44 for any eclipse, 0.21-0.25 for a full one.
  - With the speed-free b_A 0.954: 0.05-0.06 for any eclipse, 0.01-0.02 for a full one.
- Eclipse length at B when it happens: at most about 7.8 h (b_B 0.933, v_B 2.67 R1/d), shorter than the 0.4-day box. The box limit
  scaled to 7.6 h is about 101 ppm.
- Coverage: usable data over 86% and 95% of the timing range in the first and third B windows, 9% in the second.

## Check 5. The Joker (APOGEE DR17), 2M19390184+4649520

- data.sdss.org is still blocked from this session (proxy: connect rejected, HTTP 403, host not allowed by the network settings).
  Not looked up.
