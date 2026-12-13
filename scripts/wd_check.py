"""Research Note check 4: a hot white dwarf in front of KOI-5833 (KIC 10850327), and its own eclipse at the other conjunction.
usage: python3 -I wd_check.py        -> prints every number in check 4 of notes/research-note-checks.md (nothing written)
Needs numpy (>= 2.0) and the PyAstronomy package (only for the Gaia DR3 G passband it bundles; nothing is fetched).

Inputs (notes/koi5833-closeout.md, Item 6; notes/koi5833_review.ipynb): R1 1.45 Rsun, M1 1.07 Msun, Teff1 5994 K, P 440.17 d;
Gaia DR4 e 0.3777 +- 0.0598, omega 22.76 +- 10.19 deg (dip conjunction A at nu = 90 - omega); quadratic LD u1 0.3054,
u2 0.3006; one-shape dip 731 ppm; small body in front at Gaia's speed: k 0.0270, b_A 0.797 (speed free: k 0.0317, b_A 0.954).

Radius for the 731 ppm dip: occultation minus self-lensing, both times the local LD factor at b_A:
  R_wd^2 = k_eff^2 R1^2 + 2 R_E^2,  k_eff^2 = 731 ppm / LD factor,  R_E^2 = 4 G M_wd d / c^2,  d = r_A = a (1 - e^2)/(1 + e cos nu_A).
Eclipse at B: full occultation, (R_wd/R1)^2 x band ratio / (1 + same); both bodies blackbodies, photon-weighted.
Kepler band: 423-897 nm top-hat (the official response could not be fetched); checked against Gaia DR3 G clipped to
420-900 nm and full Gaia G.
Last part: the same radius on check 3's inputs (R* 1.4876, M1 1.10, uniform disc, circular or eccentric separation) and the
ratio to Eggleton's cold radius (Verbunt & Rappaport 1988, eq. 5), as in notes/rn_checks/wd_selflens.py.
"""
import importlib.util, os
import numpy as np

G, c, h, kB = 6.674e-11, 2.998e8, 6.626e-34, 1.381e-23
Msun, Rsun, AU, day = 1.989e30, 6.957e8, 1.496e11, 86400.0
R1, M1, T1, P = 1.45, 1.07, 5994.0, 440.17
e, w = 0.3777, np.radians(22.76)
u1, u2 = 0.3054, 0.3006
DEPTH = 731e-6
B_A = 0.797
MASSES = (0.2, 0.3, 0.4, 0.5, 0.6)


def ld(mu): return 1 - u1*(1 - mu) - u2*(1 - mu)**2
mean_I = 1 - u1/3 - u2/6

# ---- bands (photon counting: weight by lambda)
lam = np.linspace(300, 1100, 8001) * 1e-9
pya = importlib.util.find_spec('PyAstronomy').submodule_search_locations[0]
lines = open(os.path.join(pya, 'pyasl', 'asl', 'aslExt_1', 'transCurves.dat')).read().splitlines()
i0 = lines.index("# BAND: 'Gaia_DR3_G'") + 2
gd = []
for ln in lines[i0:]:
    if ln.startswith('#'): break
    gd.append([float(x) for x in ln.split()])
gd = np.array(gd)
assert gd[0, 0] == 3200 and gd[-1, 0] == 10500
gaiaG = np.interp(lam*1e10, gd[:, 0], gd[:, 1], left=0, right=0)
bands = {
    'top-hat 423-897 nm': ((lam > 423e-9) & (lam < 897e-9)).astype(float),
    'Gaia G x 420-900 nm': gaiaG * ((lam > 420e-9) & (lam < 900e-9)),
    'Gaia G (full)': gaiaG,
}
def planck(T): return 2*h*c**2/lam**5 / np.expm1(h*c/(lam*kB*T))
def band_ratio(T2, S):  # surface-brightness ratio white dwarf / star in the band
    return np.trapezoid(planck(T2)*S*lam, lam) / np.trapezoid(planck(T1)*S*lam, lam)
def nauenberg(M): x = M/1.44; return 0.0112*np.sqrt(x**(-2/3) - x**(2/3))
def eggleton(m):
    mch, mp = 1.44, 0.00057
    return 0.0114*np.sqrt((m/mch)**(-2/3) - (m/mch)**(2/3)) * (1 + 3.5*(m/mp)**(-2/3) + mp/m)**(-2/3)

# ---- geometry
nuA = np.pi/2 - w
rA_over_a = (1 - e**2)/(1 + e*np.cos(nuA))
ratio = (1 + e*np.sin(w))/(1 - e*np.sin(w))
print(f'r_A/a {rA_over_a:.4f}; b_B/b_A {ratio:.3f}; v_B/v_A {1/ratio:.3f}')
rng = np.random.default_rng(1)
es = rng.normal(0.3777, 0.0598, 400000); ws = np.radians(rng.normal(22.76, 10.19, 400000))
rs = (1 + es*np.sin(ws))/(1 - es*np.sin(ws))
print('ratio 16/50/84%:', np.percentile(rs, [16, 50, 84]).round(3))
for bA in (0.797, 0.954):
    print(f'b_A {bA}: b_B nominal {bA*ratio:.3f}; 16-84% {np.percentile(bA*rs, 16):.3f}-{np.percentile(bA*rs, 84):.3f}')
    for k in (0.0273, 0.0326, 0.0423):
        bB = bA*rs
        print(f'   k {k}: P(any eclipse at B) {np.mean(bB < 1 + k):.3f}; P(full) {np.mean(bB < 1 - k):.3f}; '
              f'ratio needed: any < {(1 + k)/bA:.3f}, full < {(1 - k)/bA:.3f}')
vA = 3.13  # Gaia's crossing speed at A, R1/d (review notebook)
for r in (1.171, 1.20, 1.25):
    bB = 0.797*r; vB = vA/r
    print(f'ratio {r}: b_B {bB:.3f}, T14 at B {24*2*np.sqrt(max(0, 1.03**2 - bB**2))/vB:.1f} h, v_B {vB:.2f} R1/d')
print('box limit (90 ppm, 9.6 h) scaled to 7.6 h:', round(90*np.sqrt(9.6/7.6)), 'ppm')

ldA = ld(np.sqrt(1 - B_A**2))/mean_I
keff2 = DEPTH/ldA
print(f'LD factor at b_A {ldA:.4f}; k_eff {np.sqrt(keff2):.4f} ({np.sqrt(keff2)*R1*109.08:.2f} R_earth)')

Ts = np.arange(4000, 20001, 1000)
Tfine = np.arange(3000, 30001, 10)
print()
for lensing in (True, False):
    print('==== lensing included' if lensing else '==== no lensing (radius = k_eff R1)')
    for M2 in MASSES:
        a = ((G*(M1 + M2)*Msun*(P*day)**2)/(4*np.pi**2))**(1/3)
        d = rA_over_a*a
        RE = np.sqrt(4*G*M2*Msun*d/c**2)/Rsun
        R2 = np.sqrt(keff2*R1**2 + (2*RE**2 if lensing else 0))
        k = R2/R1
        print(f'M {M2:.1f}: a {a/AU:.3f} AU, d_A {d/AU:.3f} AU, R_E {RE:.4f} Rsun, lens {2*(RE/R1)**2*ldA*1e6:.0f} ppm, '
              f'R_wd {R2:.4f} Rsun = {R2*109.08:.2f} R_earth (k {k:.4f}; zero-T WD Nauenberg {nauenberg(M2):.4f}, '
              f'Eggleton {eggleton(M2):.5f}; R_wd/Eggleton {R2/eggleton(M2):.2f})')
        for bn, S in bands.items():
            dep = np.array([k**2*band_ratio(T, S)/(1 + k**2*band_ratio(T, S)) for T in Ts])
            df = np.array([k**2*band_ratio(T, S)/(1 + k**2*band_ratio(T, S)) for T in Tfine])
            t90 = Tfine[np.argmax(df > 90e-6)] if (df > 90e-6).any() else None
            t180 = Tfine[np.argmax(df > 180e-6)] if (df > 180e-6).any() else None
            print(f'   {bn:20s} coolest > 90 ppm: {t90} K; > 180 ppm: {t180} K')
            if bn.startswith('top-hat'):
                print('     depth ppm at T 4k..20k:', ' '.join(f'{x*1e6:.0f}' for x in dep))
        print()

# ---- check 3 against check 4: what moves the radius
print('==== radius for 731 ppm, check 3 inputs (R* 1.4876, M1 1.10, uniform disc) against check 4')
for M2 in MASSES:
    out = []
    for Rs, Mp, sep, ldf in ((1.4876, 1.10, 1.0, 1.0), (1.4876, 1.10, rA_over_a, 1.0), (R1, M1, rA_over_a, ldA)):
        a = ((G*(Mp + M2)*Msun*(P*day)**2)/(4*np.pi**2))**(1/3)
        RE2 = 4*G*M2*Msun*sep*a/c**2/Rsun**2
        out.append(np.sqrt(DEPTH/ldf*Rs**2 + 2*RE2))
    print(f'M {M2:.1f}: check 3 circular {out[0]:.4f}, check 3 eccentric {out[1]:.4f}, check 4 {out[2]:.4f} Rsun; '
          f'over Eggleton cold radius {eggleton(M2):.5f}: {out[0]/eggleton(M2):.2f}, {out[1]/eggleton(M2):.2f}, {out[2]/eggleton(M2):.2f}')
