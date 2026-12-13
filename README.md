# Code and data for "Two Kepler planet candidates that Gaia DR4 shows to be binary stars"

Douglas Chini. Research Note, December 2026.

This folder holds the scripts, result tables and input data behind the note's two cases: KOI-5833.01 (KIC 10850327, Gaia DR4 2131133948754549376) and KOI-2677.01 (KIC 9958387, Gaia DR4 2128520920714120192). It is a snapshot of a private working repository at commit `48522e0` (12 December 2026). `MANIFEST.md` lists every file here.

## Status

No professional astronomer has reviewed this work. The code was written and run by Claude (Anthropic) under Douglas Chini's direction: Claude Code (Claude Opus 5.5, with Claude Sonnet 5.5 for one reproduction run) ran the analysis, and Claude Science (Claude Fable 5.2) re-derived the results with independent code.

## What is here

| Path | What it holds |
|---|---|
| `scripts/` | The pipeline. `archive_filter.py`, `tier1.py` and `tier2.py` match every Kepler Object of Interest (KOI) to Gaia DR4 and test the matches. `tier3_*.py` and `koi5833_*.py` fit the Kepler dips and the velocities. `wd_check.py` is the white-dwarf check and `kepler509_check.py` the Kepler-509 check. |
| `tier1.csv`, `tier1_gaia_sources.csv`, `archive_filter_counts.csv`, `archive_filter_matches/`, `period_match_test.csv` | The match of all KOIs to Gaia DR4: 8,214 stars uploaded, 997 with a Gaia entry, 379 KOIs labelled "same period". |
| `tier2.csv`, `tier2_gaia_rows/` | The twelve KOIs that share a Gaia period and are still a candidate or confirmed planet in at least one catalogue, with Gaia's rows for them and the timing of Gaia's conjunction against the Kepler dips. |
| `tier3_*.csv` | Dip fits, tests at the other conjunction, velocities and literature screen for the Tier 3 KOIs, including KOI-2677.01. `tier3_koi2677_apogee.csv` holds the pipeline's fits at the APOGEE orbit's speed. |
| `koi5833_*.csv`, `orbit_geometry.csv`, `conj_windows.csv` | KOI-5833.01: dip fits and tests, catalogue status, velocity search, orbit geometry and conjunction windows. Several of these tables also carry rows for other stars of an earlier 113-star run. |
| `lightcurves/10850327/`, `lightcurves/9958387/`, `lightcurves/11133306/` | Kepler long-cadence light curves of the two stars and of Kepler-509, as downloaded from MAST (51 FITS files). The first two are the files of the original run. Kepler-509's were downloaded again on 13 December 2026. |
| `gaia_queries/`, `other_queries/` | The saved Gaia DR4, NASA Exoplanet Archive, VizieR and SIMBAD query results that the KOI-5833 scripts read. |
| `notes/koi5833_review.ipynb`, `notes/koi5833-closeout.md` | The independent refit of the KOI-5833.01 dips and its write-up. The note's fit figures for that star come from here. |
| `notes/koi2677_review.py`, `notes/koi2677_review_output.txt` | The independent refit of the KOI-2677.01 dips and velocities, and what it prints. The note's fit figures for that star come from here. |
| `notes/bulk_tier3_review.ipynb` | The independent fits to the APOGEE velocities of KOI-2677.01 and its conjunction timing. |
| `kepler509/` | The Kepler-509 check of the note's Limits section: the original results (`checks.csv`), the star's catalogue row (`screen.csv`) and Gaia's rows for it. |
| `notes/research-note-checks.md`, `notes/rn_checks/` | Checks made for the note: Gaia DR3 lookups, APOGEE DR17 catalogue lookups, and a white dwarf in front of KOI-5833 (`wd_selflens.py`, `wd_selflens.csv`). |
| `sb1_followup/corr_order_check.csv` | A test of the order of Gaia's correlation list for spectroscopic orbits, written by `scripts/corr_order_check.py`. |
| `Citation_check_table.pdf` | Each citation in the note checked against the cited paper, with a link to the page. |

## Where the note's numbers come from

| In the note | Table, notebook or printout | Code |
|---|---|---|
| Counts in the Method section | `archive_filter_counts.csv`, `tier1.csv`, `tier2.csv` | `archive_filter.py`, `tier1.py`, `tier2.py` |
| Gaia's conjunction against the dips, both stars | `tier2.csv` (`conj_offset_corr_d`, `conj_offset_sigma_corr_d`) | `tier2.py` |
| KOI-5833.01: chi-squared of each model, the hidden body's radius, the other conjunction, the dip at BKJD 1201.40 | `notes/koi5833_review.ipynb`, summarised in `notes/koi5833-closeout.md` (Item 6) | the notebook's own cells |
| KOI-5833.01: the pipeline's own fits of the same three dips | `koi5833_dip_fits.csv`, `koi5833_dip_tests.csv`, `koi5833_dip_baseline_scan.csv` | `koi5833_dips.py` |
| KOI-5833.01: velocity sign and which body is in front | `koi5833_omega_convention.csv`, `koi5833_rv_search.csv`, `koi5833_rv_vs_gaia.csv` | `koi5833_omega_check.py`, `koi5833_rv_search.py` |
| KOI-2677.01: depth and duration of the dips, chi-squared of each model, how much of the companion is covered, the crossing speed, the other conjunction, the APOGEE orbit | `notes/koi2677_review_output.txt` | `notes/koi2677_review.py` (its header maps each part to Table 1) |
| KOI-2677.01: the APOGEE orbit's period error and conjunction timing | `tier3_rv.csv`, `notes/bulk_tier3_review.ipynb` | the notebook's own cells |
| KOI-2677.01: the pipeline's own fits of the six dips and the other conjunction | `tier3_dip_fits.csv`, `tier3_dip_tests.csv`, `tier3_other_conjunction.csv`, `tier3_koi2677_apogee.csv` | `tier3_dips.py`, `tier3_koi2677_apogee.py` |
| White dwarf in front of KOI-5833: lensing and size | `notes/rn_checks/wd_selflens.csv`, `notes/research-note-checks.md` | `notes/rn_checks/wd_selflens.py`, `scripts/wd_check.py` |
| Kepler-509: the 2.44-day orbit at 6.5 sigma, 39 ppm of beaming expected, 1 ppm seen | `kepler509/checks.csv` | `scripts/kepler509_check.py` |

The pipeline's fit of KOI-2677.01 (`tier3_koi2677_apogee.csv`) and the independent refit (`notes/koi2677_review.py`) use different data masks, 761 and 851 points, so their chi-squared values differ. They rank the models the same way. Table 1 quotes the refit.

One figure in the note cannot be recomputed from this folder: for KOI-2677.01, the period in the APOGEE DR17 catalogue of orbit fits. It was read by hand from the catalogue file.

## Running the code

Python 3.13 with numpy, pandas, astropy, scipy, emcee and batman-package; `wd_check.py` also needs PyAstronomy. Run each script with `python3 -I` and pass this folder, for example `python3 -I scripts/koi5833_dips.py .`

Rerun check, 12 and 13 December 2026, from this folder alone (Python 3.13.18, numpy 2.5.3, pandas 3.0.5, astropy 8.0.3, scipy 1.18.1, emcee 3.1.6, batman-package 2.5.3, PyAstronomy 0.25.0):

| Script | Result |
|---|---|
| `notes/koi2677_review.py` | Runs in about 2 minutes. All 81 lines it prints match the output stored in the original notebooks. |
| `scripts/kepler509_check.py` | Runs in 4 s. Six of its seven rows match `kepler509/checks.csv` exactly, including the 39.4 ppm expected and the 1.0 ppm seen. The seventh, a box search that the note does not quote, needs NASA's cumulative KOI table, which is not in this folder. |
| `notes/rn_checks/wd_selflens.py` | Runs. `wd_selflens.csv` is rewritten byte for byte. |
| `scripts/wd_check.py` | Runs in 22 s and prints the figures of check 4 in `notes/research-note-checks.md`. |
| `scripts/koi5833_omega_check.py` | Runs. `koi5833_omega_convention.csv` is rewritten byte for byte. |
| `scripts/koi5833_rv_search.py` | Runs. Both of its tables are rewritten byte for byte. |
| `scripts/koi5833_dips.py` | Runs in 76 s. `koi5833_dip_baseline_scan.csv` is byte for byte. Every best-fit chi-squared, dip time and test statistic is identical. The sampled (emcee) medians and error bars differ: dip depths by up to 16 ppm, durations by up to 0.5 h, and the radius ratio of the single-dip limb-darkened fits by more. The emcee and batman versions of the original run were not recorded. |
| `scripts/tier2.py`, `scripts/tier3_dips.py`, `scripts/tier3_koi2677_apogee.py` | Stop at once: they read `cache/archive_filter/nea_cumulative_koi.csv`, which is not in this folder. |
| `scripts/orbit_geometry.py`, `scripts/koi5833_catalogue_status.py` | Stop at once: they read tables of the 113-star run that are not in this folder. |
| `scripts/corr_order_check.py` | Needs the Gaia archive (network). |

Inputs that are not in this folder:

- `cache/`: the NASA Exoplanet Archive cumulative KOI table and the bulk-run downloads. `archive_filter.py` and the `tier*` scripts fetch them again.
- The catalogue table of Lissauer et al. (2024, PSJ, 5, 152), read by `tier1.py`, `tier3_dips.py`, `tier3_koi2677_apogee.py` and `koi5833_catalogue_status.py` as `other_queries/lissauer23/Table_1.txt`.
- The candidate lists, Gaia tables and control samples of the 113-star run, read by `results.py`, which `orbit_geometry.py` imports.

## Data sources and credit

The files under `lightcurves/`, `gaia_queries/`, `other_queries/`, `tier2_gaia_rows/`, `archive_filter_matches/`, `kepler509/gaia_rows_*.csv` and `notes/rn_checks/` hold data from the archives below.

- **Gaia DR4.** Data from the European Space Agency (ESA) mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC). Credit: ESA/Gaia/DPAC. The archive's acknowledgement text: https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/
- **Kepler.** Light curves collected by NASA's Kepler mission and obtained from the Mikulski Archive for Space Telescopes (MAST) at the Space Telescope Science Institute, which the Association of Universities for Research in Astronomy operates under NASA contract NAS5-26555. MAST's acknowledgement text: https://archive.stsci.edu/acknowledgments.html
- **SDSS-IV APOGEE.** Velocities from Data Release 17 of the Sloan Digital Sky Survey IV (Abdurro'uf et al. 2022, ApJS, 259, 35), read through VizieR. SDSS-IV was funded by the Alfred P. Sloan Foundation, the U.S. Department of Energy Office of Science and the Participating Institutions. The survey's full acknowledgment: https://www.sdss4.org/collaboration/citing-sdss/
- **NASA Exoplanet Archive.** Operated by the California Institute of Technology under contract with NASA, under the Exoplanet Exploration Program (Christiansen et al. 2025). The archive's acknowledgment text: https://exoplanetarchive.ipac.caltech.edu/docs/acknowledge.html
- **VizieR and SIMBAD.** The VizieR catalogue access tool (DOI 10.26093/cds/vizier) and the SIMBAD database, both operated at CDS, Strasbourg Astronomical Observatory, France. CDS's acknowledgement text: https://cds.unistra.fr/help/acknowledgement

## Licence

- **Code:** MIT License. See `LICENSE`.
- **Tables and notes:** Creative Commons Attribution 4.0 International (CC BY 4.0). See `LICENSE-CC-BY-4.0.md`, which also lists which files each licence covers.
- **Data from the archives:** not covered by either licence. They stay under the terms of the archives named above.
