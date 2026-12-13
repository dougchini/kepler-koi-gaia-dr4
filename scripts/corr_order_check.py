"""Check the order of the SB1 'correlations' vector in Gaia DR4 nss_two_body_orbit (8 December 2026).

Usage: python3 -I scripts/corr_order_check.py <repo root>

The DR4 data model (nss_two_body_orbit, field bit_index) gives SB1 as center_of_mass_velocity, period,
semi_amplitude_primary, eccentricity, arg_periastron, t_periastron; the 7 December review assumed period first. The two
orders differ only in the first two parameters, so in the column-major upper triangle C[0] (the gamma-P pair) is the same in both, while the
gamma-K1 correlation is C[1] in the data-model order and C[2] in the other. rvs_two_body_orbit, an independent fit to
Gaia's RVS velocities, gives the gamma-K1 correlation alone (center_of_mass_vel_semi_ampl_corr). Test 1: every source with an SB1
row and an RVS orbit at the same period (within 1%) is compared on both candidates (inconclusive: the RVS value
tracks none of the 15 entries). Test 2, below, uses the time-averaged velocity. Output: corr_order_check.csv.
"""
import os, sys
import numpy as np, pandas as pd

ROOT = os.path.abspath(sys.argv[1])
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
sys.argv = [sys.argv[0], ROOT]
import archive_filter as AF
AF.C = os.path.join(ROOT, 'cache', 'sb1_followup'); os.makedirs(AF.C, exist_ok=True)

ADQL = """SELECT n.source_id, n.bit_index, n.correlations, n.period AS p_nss, n.eccentricity AS e_nss,
 n.semi_amplitude_primary AS k_nss, n.semi_amplitude_primary_error AS k_err_nss,
 r.period AS p_rvs, r.semi_amplitude_primary AS k_rvs, r.eccentricity AS e_rvs,
 r.center_of_mass_vel_semi_ampl_corr AS corr_gk_rvs
FROM gaiadr4.nss_two_body_orbit AS n JOIN gaiadr4.rvs_two_body_orbit AS r ON r.source_id = n.source_id
WHERE n.solution_type = 'SB1' AND ABS(n.period - r.period) < 0.01*n.period"""

d = pd.read_csv(AF.gaia_async('corr_order_sb1_rvs', ADQL))
c = np.array([[float(x) for x in s.strip('()[]{}').split(',')[:3]] for s in d.correlations])
d['c0'], d['c1_gk_if_datamodel'], d['c2_gk_if_period_first'] = c[:, 0], c[:, 1], c[:, 2]
d = d[np.isfinite(d.corr_gk_rvs) & np.isfinite(d.c1_gk_if_datamodel) & np.isfinite(d.c2_gk_if_period_first)]
out = []
for lab, col in (('data model (gamma, P, K1, ...)', 'c1_gk_if_datamodel'), ('period first (P, gamma, K1, ...)', 'c2_gk_if_period_first')):
    x, y = d[col].values, d.corr_gk_rvs.values
    out.append(dict(order=lab, n=len(d), pearson_r=round(np.corrcoef(x, y)[0, 1], 3), median_abs_diff=round(np.median(np.abs(x - y)), 3),
                    same_sign_fraction=round(np.mean(np.sign(x) == np.sign(y)), 3)))
# Test 2: the velocities fix their time average, gamma + K1 e cos(omega), better than gamma alone, so corr(gamma, K1) has the
# sign of -e cos(omega) and corr(gamma, e) that of -cos(omega); the period has no such dependence. gamma-K1 is C[1] in the
# data-model order and C[2] if period comes first; gamma-e is C[3] and C[4] respectively.
ADQL2 = """SELECT TOP 40000 source_id, correlations, eccentricity, arg_periastron
FROM gaiadr4.nss_two_body_orbit WHERE solution_type = 'SB1' AND bit_index = 127 AND eccentricity > 0.1"""
e = pd.read_csv(AF.gaia_async('corr_order_sb1_gamma', ADQL2))
ce = np.array([[float(x) for x in s.strip('()[]{}').split(',')] for s in e.correlations])
cw = np.cos(np.radians(e.arg_periastron.values))
for lab, kk, ke in (('data model (gamma, P, K1, ...)', 1, 3), ('period first (P, gamma, K1, ...)', 2, 4)):
    for what, k, pred in (('corr(gamma, K1) against -e cos(omega)', kk, -e.eccentricity.values*cw), ('corr(gamma, e) against -cos(omega)', ke, -cw)):
        out.append(dict(order=f'{lab}: {what}', n=len(e), pearson_r=round(np.corrcoef(pred, ce[:, k])[0, 1], 3),
                        median_abs_diff=np.nan, same_sign_fraction=round(np.mean(np.sign(pred) == np.sign(ce[:, k])), 3)))
# layout check: the matrices must be positive definite; column-major against row-major
pc = [(i, j) for j in range(6) for i in range(j)]; pr = [(i, j) for i in range(6) for j in range(i + 1, 6)]
def n_bad(pairs):
    nb = 0
    for row in ce:
        M = np.eye(6)
        for k, (i, j) in enumerate(pairs): M[i, j] = M[j, i] = row[k]
        nb += np.linalg.eigvalsh(M).min() <= 0
    return int(nb)
out.append(dict(order='layout: column-major (as documented)', n=len(e), not_positive_definite=n_bad(pc)))
out.append(dict(order='layout: row-major', n=len(e), not_positive_definite=n_bad(pr)))
res = pd.DataFrame(out)
res.to_csv(os.path.join(ROOT, 'sb1_followup', 'corr_order_check.csv'), index=False)
print(res.to_string(index=False))
