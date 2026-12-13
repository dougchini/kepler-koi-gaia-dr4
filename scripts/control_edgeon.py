"""Control for the edge-on test: every Gaia DR4 orbit solution with an inclination in the Kepler field
(279.5 <= ra <= 301.8, 36.5 <= dec <= 52.5; four saved chunks, 62491 rows = the archive's own count).
Writes control_edgeon.csv: share within 2 and 3 degrees of edge-on by significance class, against the isotropic expectation sin(d).
usage: python3 -I control_edgeon.py <project_dir>"""
import sys, numpy as np, pandas as pd
OUT = sys.argv[1]; Q = OUT + '/gaia_queries'
c = pd.concat(pd.read_csv(f'{Q}/control_orb_{i}.csv', dtype={'source_id': str}) for i in range(4))
n_archive = int(pd.read_csv(f'{Q}/control_count.csv').n_incl.iloc[0])
assert len(c) == n_archive, f'chunks hold {len(c)} rows but the archive counts {n_archive}'
c['d'] = (c.inclination - 90).abs()
rows = []
for name, x in [('all solution types', c)] + [(t, c[c.solution_type == t]) for t in ('Orbital', 'AstroSpectroSB1', 'OrbitalAlternative', 'OrbitalPoorlyConstrained')]:
    for lab, lo, hi in (('below 5', 0, 5), ('5-10', 5, 10), ('10-25', 10, 25), ('25+', 25, np.inf), ('all', 0, np.inf)):
        s = x[(x.significance >= lo) & (x.significance < hi)]; n = len(s)
        if not n: continue
        k2, k3 = int((s.d <= 2).sum()), int((s.d <= 3).sum())
        rows.append(dict(solution_type=name, significance=lab, n=n, n_within_2deg=k2, pct_within_2deg=round(100*k2/n, 2), pct_2deg_1sigma=round(100*np.sqrt(k2)/n, 2),
                         n_within_3deg=k3, pct_within_3deg=round(100*k3/n, 2), pct_3deg_1sigma=round(100*np.sqrt(k3)/n, 2),
                         isotropic_pct_2deg=round(100*np.sin(np.radians(2)), 2), isotropic_pct_3deg=round(100*np.sin(np.radians(3)), 2),
                         median_inclination_error_deg=round(float(s.inclination_error.median()), 2)))
t = pd.DataFrame(rows); t.to_csv(OUT + '/control_edgeon.csv', index=False); print(t.to_csv(index=False), end='')
