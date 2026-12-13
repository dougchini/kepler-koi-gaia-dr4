"""White dwarf passing in front of KOI-5833 (KIC 10850327): occultation depth minus self-lensing brightening.

usage: python3 -I wd_selflens.py OUTDIR      writes OUTDIR/wd_selflens.csv

Inputs (from the Research Note request): R* = 1.4876 Rsun, M1 = 1.10 Msun, P = 440.17 d, observed dip 731 ppm.

Model (uniform stellar disc, lens well inside the disc, R_E << R*; Agol 2003, ApJ 594, 449):
  lensing brightening      L = [R* sqrt(R*^2 + 4 R_E^2) - R*^2] / R*^2  ~= 2 R_E^2 / R*^2
  occultation              O = (R_wd^2 - th_-^2) / R*^2,  th_- = [sqrt(R*^2 + 4 R_E^2) - R*] / 2  (inner-image radius, ~ R_E^2/R*)
  net dip                  D = O - L   (positive = dimming)
  Einstein radius          R_E^2 = 4 G M_wd d / c^2, d = star-white dwarf separation at the conjunction
Limb darkening multiplies O and L by the same local factor I(b)/<I> for a lens much smaller than the star, so it
changes neither the sign of D nor the ratio of terms; the uniform-disc numbers are what is tabulated.

Separation d, two cases:
  circ: circular orbit, d = a, a^3 = G (M1 + M_wd) P^2 / (4 pi^2)
  gaia: Gaia DR4 e = 0.378, omega = 22.8 deg, conjunction at the dips (nu + omega = 90 deg; same point of the orbit for
        either node choice), d = a (1 - e^2) / (1 + e sin omega) = 0.7476 a

Cold white-dwarf radius: Eggleton's zero-temperature mass-radius relation as given by Verbunt & Rappaport 1988 (ApJ 332, 193,
eq. 5), mu_e = 2:
  R/Rsun = 0.0114 [ (M/Mch)^(-2/3) - (M/Mch)^(2/3) ]^(1/2) [ 1 + 3.5 (M/Mp)^(-2/3) + (Mp/M)^(-1) ]^(-2/3),
  Mch = 1.44 Msun, Mp = 0.00057 Msun.
Nauenberg 1972 (ApJ 175, 417; R/Rsun = 0.0112 [(M/1.454)^(-2/3) - (M/1.454)^(2/3)]^(1/2)) is also listed as a check.
Radius needed: R_wd such that D = 731 ppm.
"""
import csv
import math
import os
import sys

GM_SUN = 1.3271244e20      # m^3 s^-2 (IAU 2015 nominal)
C = 299792458.0            # m s^-1
R_SUN = 6.957e8            # m (IAU 2015 nominal)
R_EARTH = 6.3781e6         # m (IAU 2015 nominal equatorial)
DAY = 86400.0

R_STAR = 1.4876 * R_SUN
M1 = 1.10
P = 440.17 * DAY
DIP = 731e-6
ECC, OMEGA_DEG = 0.378, 22.8
GAIA_SEP_FACTOR = (1 - ECC**2) / (1 + ECC * math.sin(math.radians(OMEGA_DEG)))


def r_eggleton(m):
    mch, mp = 1.44, 0.00057
    return 0.0114 * math.sqrt((m / mch) ** (-2 / 3) - (m / mch) ** (2 / 3)) * \
        (1 + 3.5 * (m / mp) ** (-2 / 3) + (mp / m)) ** (-2 / 3)


def r_nauenberg(m):
    mch = 1.454
    return 0.0112 * math.sqrt((m / mch) ** (-2 / 3) - (m / mch) ** (2 / 3))


def terms(m_wd, d, r_wd):
    re2 = 4 * GM_SUN * m_wd * d / C**2
    root = math.sqrt(R_STAR**2 + 4 * re2)
    lens = (R_STAR * root - R_STAR**2) / R_STAR**2
    th_minus = (root - R_STAR) / 2
    occ = (r_wd**2 - th_minus**2) / R_STAR**2 if r_wd is not None else None
    return math.sqrt(re2), lens, th_minus, occ


def needed_radius(lens, th_minus):
    return math.sqrt((DIP + lens) * R_STAR**2 + th_minus**2)


def main(outdir):
    rows = []
    for i in range(9):
        m = round(0.20 + 0.05 * i, 2)
        a = (GM_SUN * (M1 + m) * P**2 / (4 * math.pi**2)) ** (1 / 3)
        r_cold = r_eggleton(m) * R_SUN
        row = {"m_wd_msun": f"{m:.2f}", "a_au": f"{a / 1.495978707e11:.4f}", "a_over_rstar": f"{a / R_STAR:.2f}",
               "r_cold_eggleton_rsun": f"{r_cold / R_SUN:.5f}", "r_cold_eggleton_rearth": f"{r_cold / R_EARTH:.3f}",
               "r_cold_nauenberg_rsun": f"{r_nauenberg(m):.5f}"}
        for tag, d in (("circ", a), ("gaia", GAIA_SEP_FACTOR * a)):
            re, lens, thm, occ = terms(m, d, r_cold)
            r_need = needed_radius(lens, thm)
            row.update({
                f"{tag}_sep_au": f"{d / 1.495978707e11:.4f}",
                f"{tag}_r_einstein_rsun": f"{re / R_SUN:.5f}",
                f"{tag}_lensing_ppm": f"{lens * 1e6:.1f}",
                f"{tag}_occultation_cold_ppm": f"{occ * 1e6:.1f}",
                f"{tag}_net_dip_cold_ppm": f"{(occ - lens) * 1e6:.1f}",
                f"{tag}_r_needed_rsun": f"{r_need / R_SUN:.5f}",
                f"{tag}_r_needed_rearth": f"{r_need / R_EARTH:.3f}",
                f"{tag}_r_needed_over_cold": f"{r_need / r_cold:.2f}",
                f"{tag}_occultation_at_needed_ppm": f"{(DIP + lens) * 1e6:.1f}",
            })
        rows.append(row)
    out = os.path.join(outdir, "wd_selflens.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"gaia separation factor {GAIA_SEP_FACTOR:.4f}; wrote {out}")


if __name__ == "__main__":
    main(sys.argv[1])
