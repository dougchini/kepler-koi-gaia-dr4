"""Edge-on control for long-period orbits: Kepler-field Gaia DR4 orbit solutions (the same 62491 rows as control_edgeon.py),
split by period (above / at or below PMIN days), eccentricity (below / at or above 0.5) and significance (below / at or above 20).
Reports, per cell, the count and the share within 3 degrees of edge-on, with a binomial 1-sigma and the isotropic expectation sin(3 deg).
Writes control_edgeon_long.csv.   usage: python3 -I control_edgeon_long.py <project_dir> [PMIN=1300]"""
import sys, numpy as np, pandas as pd
OUT = sys.argv[1]; PMIN = float(sys.argv[2]) if len(sys.argv) > 2 else 1300.0; Q = OUT + '/gaia_queries'
c = pd.concat(pd.read_csv(f'{Q}/control_orb_{i}.csv', dtype={'source_id': str}) for i in range(4))
assert len(c) == int(pd.read_csv(f'{Q}/control_count.csv').n_incl.iloc[0]) and c[['period', 'eccentricity', 'significance', 'inclination']].notna().all().all()
c['d'] = (c.inclination - 90).abs(); ISO = 100*np.sin(np.radians(3))
rows = []
for plab, pm in ((f'above {PMIN:.0f} d', c.period > PMIN), (f'{PMIN:.0f} d or less', c.period <= PMIN)):
    for elab, em in (('below 0.5', c.eccentricity < 0.5), ('0.5 or more', c.eccentricity >= 0.5), ('all', c.period > 0)):
        for slab, sm in (('below 20', c.significance < 20), ('20 or more', c.significance >= 20), ('all', c.period > 0)):
            s = c[pm & em & sm]; n = len(s); k = int((s.d <= 3).sum()); p = k/n if n else np.nan
            rows.append(dict(period=plab, eccentricity=elab, significance=slab, n=n, n_within_3deg=k, pct_within_3deg=round(100*p, 2), pct_1sigma=round(100*np.sqrt(p*(1-p)/n), 2) if n else np.nan,
                             isotropic_pct=round(ISO, 2), ratio_to_isotropic=round(100*p/ISO, 2), median_inclination_error_deg=round(float(s.inclination_error.median()), 2), median_period_d=round(float(s.period.median()))))
t = pd.DataFrame(rows); t.to_csv(OUT + '/control_edgeon_long.csv', index=False); print(t.to_csv(index=False), end='')
