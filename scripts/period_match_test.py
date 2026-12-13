"""Bulk run, period-match test (counts only; no star is labelled).

For every KOI on a star in archive_filter_matches/, and every Gaia solution matched to that
star, take ratio = Kepler period / Gaia period (eclipsing binaries: Gaia period = 1/frequency,
error = frequency_error / frequency**2). Per table, count KOIs with a ratio within 1% of
1, of 1/2 and of 2 (|ratio/target - 1| < 0.01). For KOIs near 1, give the median and
90th percentile of z = |P_kepler - P_gaia| / sqrt(err_kepler**2 + err_gaia**2), with
err_kepler the mean of |koi_period_err1| and |koi_period_err2|. If a KOI has several
Gaia solutions in a window, the one with the ratio closest to the target is used.

usage: python3 -I scripts/period_match_test.py <repo_root>
Reads cache/archive_filter/nea_cumulative_koi.csv (written by archive_filter.py) and
archive_filter_matches/*.csv. Writes period_match_test.csv.
"""
import csv, math, os, statistics, sys

ROOT = os.path.abspath(sys.argv[1])
TABLES = ['orbit', 'velocity_orbit', 'eclipsing_binary']
TARGETS = {'1': 1.0, '1/2': 0.5, '2': 2.0}
TOL = 0.01


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def pct(v, q):
    v = sorted(v); i = q * (len(v) - 1); lo = math.floor(i); hi = math.ceil(i)
    return v[lo] + (v[hi] - v[lo]) * (i - lo)


kois = {}
for r in csv.DictReader(open(os.path.join(ROOT, 'cache', 'archive_filter', 'nea_cumulative_koi.csv'))):
    e1, e2 = num(r['koi_period_err1']), num(r['koi_period_err2'])
    err = (abs(e1) + abs(e2)) / 2 if e1 is not None and e2 is not None else None
    kois.setdefault(int(r['kepid']), []).append((r['kepoi_name'], num(r['koi_period']), err))

out = []
print(f"{'table':18s}{'KOIs':>6s}{'pairs':>7s}{'ratio~1':>9s}{'~1/2':>6s}{'~2':>5s}"
      f"{'z_n':>6s}{'z_median':>10s}{'z_p90':>9s}")
for t in TABLES:
    pairs = {}
    for g in csv.DictReader(open(os.path.join(ROOT, 'archive_filter_matches', f'match_{t}.csv'))):
        if t == 'eclipsing_binary':
            f, fe = num(g['frequency']), num(g['frequency_error'])
            pg = 1 / f if f else None
            eg = fe / f ** 2 if (f and fe is not None) else None
        else:
            pg, eg = num(g['period']), num(g['period_error'])
        for name, pk, ek in kois[int(g['kepid'])]:
            if pk and pg:
                pairs.setdefault(name, []).append((pk / pg, pk, ek, pg, eg))
    n_pairs = sum(len(v) for v in pairs.values())
    row = {'table': t, 'kois_tested': len(pairs), 'koi_gaia_pairs': n_pairs}
    z = []
    for lab, tgt in TARGETS.items():
        hit = 0
        for name, v in pairs.items():
            near = [p for p in v if abs(p[0] / tgt - 1) < TOL]
            if not near:
                continue
            hit += 1
            if lab == '1':
                _, pk, ek, pg, eg = min(near, key=lambda p: abs(p[0] - 1))
                if ek is not None and eg is not None and (ek > 0 or eg > 0):
                    z.append(abs(pk - pg) / math.hypot(ek, eg))
        row[f'within_1pct_of_{lab}'] = hit
    row['near1_with_errors'] = len(z)
    row['near1_z_median'] = f'{statistics.median(z):.3g}' if z else ''
    row['near1_z_p90'] = f'{pct(z, 0.9):.3g}' if z else ''
    out.append(row)
    print(f"{t:18s}{row['kois_tested']:6d}{n_pairs:7d}{row['within_1pct_of_1']:9d}{row['within_1pct_of_1/2']:6d}"
          f"{row['within_1pct_of_2']:5d}{len(z):6d}{row['near1_z_median']:>10s}{row['near1_z_p90']:>9s}")

with open(os.path.join(ROOT, 'period_match_test.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
