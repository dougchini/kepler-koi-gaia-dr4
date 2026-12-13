"""Which orbital periods do the APOGEE visit velocities of a star allow on their own?   usage: python3 -I apogee_rv_period.py <project_dir> <kic> <visits.tsv> <event_bkjd> [<lo> <hi> <step>]
For each trial period, a Keplerian orbit is fitted (grid in eccentricity and periastron time; systemic velocity, amplitude and omega
solved linearly).  Visit errors: APOGEE's own with a 0.2 km/s floor added in quadrature.  Reported per period: best chi2, e, periastron
time, K, omega, the two conjunction times nearest the Kepler event, and whether RV says the companion is in front or behind there
(RV positive = receding: in front where nu+omega = 90 deg, behind where nu+omega = 270 deg)."""
import sys, numpy as np, pandas as pd
OUT, KIC, TSV, T_EV = sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4])
L = [l.rstrip('\n').split('\t') for l in open(TSV) if l.strip() and not l.startswith('#')]; h = [x.strip() for x in L[0]]
v = pd.DataFrame([[x.strip() for x in r] for r in L[3:]], columns=h)
t = v.JD.astype(float).values - 2454833.0; rv = v.VHelio.astype(float).values; err = np.hypot(v.e_RV.astype(float).values, 0.2); w = 1/err**2
ES = np.arange(0.0, 0.96, 0.01)
def nu_of(P, tp, e):
    M = 2*np.pi*(t[None, None, :] - tp[None, :, None])/P; E = M + e[:, None, None]*np.sin(M)
    for _ in range(40): E = E - (E - e[:, None, None]*np.sin(E) - M)/(1 - e[:, None, None]*np.cos(E))
    return 2*np.arctan2(np.sqrt(1 + e[:, None, None])*np.sin(E/2), np.sqrt(1 - e[:, None, None])*np.cos(E/2))
def best_for(P):
    tp = np.arange(t.min() - P, t.min(), max(P/600, 1.0)) + P*np.ceil((2800 - t.min())/P)       # one full period of periastron times
    nu = nu_of(P, tp, ES); X = np.stack([np.ones_like(nu), np.cos(nu), np.sin(nu)], axis=-1)   # v = g + C cos(nu) + S sin(nu)
    A = np.einsum('etni,etnj,n->etij', X, X, w); b = np.einsum('etni,n,n->eti', X, rv, w)
    A = A + 1e-9*np.eye(3); p = np.linalg.solve(A, b[..., None])[..., 0]; res = rv - np.einsum('etni,eti->etn', X, p); chi = np.einsum('etn,n->et', res**2, w)
    i, j = np.unravel_index(np.argmin(chi), chi.shape); g, C, S = p[i, j]; K = float(np.hypot(C, S)); om = float(np.degrees(np.arctan2(-S, C)) % 360); e = float(ES[i])
    conj = {}
    for lab, nu0 in (('front', 90.0), ('behind', 270.0)):
        n = np.radians(nu0 - om); E = 2*np.arctan2(np.sqrt(1 - e)*np.sin(n/2), np.sqrt(1 + e)*np.cos(n/2)); tc = tp[j] + (E - e*np.sin(E))/(2*np.pi)*P
        conj[lab] = float(tc + P*np.round((T_EV - tc)/P) - T_EV)
    return dict(period_d=round(float(P), 1), chi2=round(float(chi[i, j]), 1), e=e, t_peri_bkjd=round(float(tp[j] % P + P*np.floor(2800/P)), 1), K_kms=round(K, 2), omega_deg=round(om, 1), gamma_kms=round(float(g - K*e*np.cos(np.radians(om))), 2),
                front_conj_minus_event_d=round(conj['front'], 1), behind_conj_minus_event_d=round(conj['behind'], 1), mass_function_msun=round(1.0361e-7*K**3*P*(1 - e*e)**1.5, 4))
FINE = len(sys.argv) > 7        # optional: <lo> <hi> <step> for a fine period grid, written to a separate file
grid = np.arange(float(sys.argv[5]), float(sys.argv[6]) + 1e-6, float(sys.argv[7])) if FINE else np.unique(np.concatenate([np.arange(600, 1400, 20), np.arange(1400, 4001, 50)]))
tab = pd.DataFrame([best_for(P) for P in grid]); cmin = tab.chi2.min(); tab['delta_chi2'] = (tab.chi2 - cmin).round(1)
tab.insert(0, 'kic', KIC); tab.to_csv(OUT + f'/apogee_rv_period_{KIC}' + ('_fine' if FINE else '') + '.csv', index=False)
print(f'# KIC {KIC}: {len(t)} visits, BKJD {t.min():.0f} to {t.max():.0f}; Kepler event at {T_EV}; lowest chi2 {cmin:.1f} for {len(t) - 6} d.o.f.')
print(tab.to_csv(index=False), end='')
