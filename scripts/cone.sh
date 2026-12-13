#!/bin/bash
# usage: cone.sh KIC RA DEC  -- one Gaia DR4 cone search (5 arcsec) around a KIC position
S=/tmp/claude-0/s/981923601787/scratchpad
COLS="source_id, ra, dec, ref_epoch, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise, astrometric_gof_al, astrometric_chi2_al, astrometric_n_good_obs_al, astrometric_matched_transits, visibility_periods_used, astrometric_params, astrometric_sigma5d_max, astrometry_origin, unreliable_astrometry, blended, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, ipd_frac_odd_win, ipd_frac_high_gof, radial_velocity, radial_velocity_error, rv_nb_transits, rv_renormalised_gof, rv_assumed_sb2, fraction_double_lined, teff, logg, mh, distance_gspphot, phot_variable_flag, phot_variable_best_class"
"$S/scripts/gq.sh" "SELECT $COLS FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',$2,$3,0.0013889))" "$S/gaia/cone_$1.csv"
