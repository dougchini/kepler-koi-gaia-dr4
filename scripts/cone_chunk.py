"""Print the ADQL for one chunk of the position match: 5-arcsec circles around KIC positions, OR'd together.
usage: python3 -I cone_chunk.py <kic_positions.csv> <chunk_index> <chunk_size>"""
import sys, csv
rows = list(csv.DictReader(open(sys.argv[1]))); i, n = int(sys.argv[2]), int(sys.argv[3])
part = rows[i*n:(i+1)*n]
COLS = ("source_id, ra, dec, ref_epoch, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise, "
        "astrometric_gof_al, visibility_periods_used, astrometric_params, astrometry_origin, ipd_frac_multi_peak, radial_velocity, radial_velocity_error, rv_nb_transits, "
        "rv_renormalised_gof, rv_assumed_sb2, fraction_double_lined, teff, logg, mh")
print(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE " + " OR ".join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r['ra']},{r['dec']},0.0013889))" for r in part))
