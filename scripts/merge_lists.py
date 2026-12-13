"""Parse the six candidate lists and merge by KIC.
Inputs are the paper tables (arXiv TeX sources, one PDF, VizieR for cross-check).
Outputs: candidates_long.csv (one row per KIC x paper x signal), stars_merged.csv (one row per KIC)."""
import re, sys, csv, math
from collections import defaultdict, OrderedDict
S, OUT = sys.argv[1], sys.argv[2]

num = r'[-+]?\d+(?:\.\d+)?'
def clean(s):
    return s.replace('$','').replace('\\,','').replace(' ','')
def val(s):
    """return (value, minus, plus) from latex like 1.2^{+0.1}_{-0.2}, (1.7^{+1.8}_{-0.5})\\times10^3, 5\\pm2, 12.3"""
    s = clean(s)
    if not s or 'nodata' in s: return (None,None,None)
    scale = 1.0
    m = re.match(r'\((.*)\)\\times10\^\{?(\d+)\}?', s)
    if m: s, scale = m.group(1), 10.0**int(m.group(2))
    m = re.match(rf'({num})', s)
    if not m: return (None,None,None)
    v = float(m.group(1)); lo = hi = None
    p = re.search(rf'\^\{{\+?({num})\}}', s); q = re.search(rf'_\{{-?({num})\}}', s)
    pm = re.search(rf'\\pm-?({num})', s)
    if p: hi = float(p.group(1))
    if q: lo = float(q.group(1))
    if pm: lo = hi = float(pm.group(1))
    f = lambda x: None if x is None else x*scale
    return (v*scale, f(lo), f(hi))
def kic_of(s):
    m = re.match(r'\s*(\d{6,8})', s)
    return int(m.group(1)) if m else None
def rows(path, start=r'\\startdata', end=r'\\enddata'):
    t = open(path, encoding='utf-8', errors='replace').read()
    out = []
    for blk in re.findall(start + r'(.*?)' + end, t, flags=re.S):
        for line in blk.split('\\\\'):
            line = '\n'.join(l for l in line.split('\n') if not l.strip().startswith('%')).strip()
            if '&' in line: out.append([c.strip() for c in line.split('&')])
    return out

C = []  # long table
def add(kic, src, P, Plo, Phi, kind, rp_re=None, mstar=None, koi='', note='', t0=None):
    C.append(OrderedDict(kic=kic, source=src, period_d=P, period_lo_d=Plo, period_hi_d=Phi, period_kind=kind,
                         rp_rearth=rp_re, mstar_msun=mstar, koi=koi, t0_bkjd=t0, note=note))
RJ = 11.209  # R_jup / R_earth

# ---- Wang+ 2015 (Planet Hunters VIII), tables of 1 / 2 / 3-4 visible transits
w = S + '/dl_wang15/x/'
wm = {}
for r in rows(w + 'stellar_params.tex'):
    k = kic_of(r[0])
    m = re.search(rf'\[({num})\.\.({num})\]', r[8])
    if k and m: wm[k] = 0.5*(float(m.group(1)) + float(m.group(2)))
for r in rows(w + 'orbital_params_1.tex'):
    k = kic_of(r[0]);
    if not k: continue
    m = re.search(rf'\[({num})\.\.({num})\]', r[3])
    add(k, 'Wang15', float(r[2]), float(m.group(1)), float(m.group(2)), 'single transit: posterior mode and range',
        val(r[7])[0], wm.get(k), r[1].strip().lstrip('0'), r[-1], val(r[8])[0])
for f, n in (('orbital_params_2.tex', '2 transits'), ('orbital_params_3.tex', '3-4 transits')):
    for r in rows(w + f):
        k = kic_of(r[0])
        if not k: continue
        P, lo, hi = val(r[2])
        add(k, 'Wang15', P, P-lo, P+hi, 'measured (' + n + ')', val(r[6])[0], wm.get(k), r[1].strip().lstrip('0'), r[-1], val(r[7])[0])

# KIC 9214713 (KOI-422) is in Wang15's stellar table and in its 'Notable False Positives' text ("one planet candidate that matches with the
# double-transit event found by Planet Hunters. Significant pixel centroid offset ..."), but in none of its candidate tables, so the paper
# gives no period, epoch or radius.  Those are taken from the KOI table (NASA Exoplanet Archive, cumulative, K00422.01, read 2026-12-05).
NOT_TABLED = 'no candidate-table row'
add(9214713, 'Wang15', 809.0142, 809.0142, 809.0142, 'measured (2 transits); period, epoch and radius from the KOI table, Wang15 gives none', 14.38, wm.get(9214713), '422',
    'likely false positive per Wang15 (pixel centroid offset); ' + NOT_TABLED, 250.6342)

# ---- Uehara+ 2016: table 1 (28 single transit events) + table 2 (MCMC periods by KOI)
t = open(S + '/dl_uehara16/x/main.tex', encoding='utf-8', errors='replace').read()
tabs = re.findall(r'\\begin\{tabular\}.*?\\end\{tabular\}', t, flags=re.S)
t1 = [x for x in tabs if 'P_{\\rm Kep, min}' in x][0]; t2 = [x for x in tabs if 'Uehara Objects of Interest' in x][0]
fit = {}
for line in t2.split('\\\\'):
    line = '\n'.join(l for l in line.split('\n') if not l.strip().startswith('%')).strip()
    c = [x.strip() for x in line.split('&')]
    m = re.search(r'(\d{3,4})', c[0].split('}')[-1]) if len(c) >= 12 else None
    if m: fit.setdefault(int(m.group(1)), []).append((val(c[5]), val(c[11])[0]))
seen = defaultdict(int)
for line in t1.split('\\\\'):
    c = [x.strip() for x in line.split('&')]
    k = kic_of(c[0].split('\n')[-1]) if c else None
    if not k or len(c) < 9: continue
    koi = int(re.search(r'(\d+)', c[1]).group(1)); i = seen[(k, koi)]; seen[(k, koi)] += 1
    pmin = val(c[8])[0]; tc = val(c[4])[0]; note = 'architecture ' + c[2] if 'nodata' not in c[2] else ''
    if koi == 847:
        if i == 0: add(k, 'Uehara16', 1106.243, 1106.236, 1106.250, 'measured (2 transits)', fit[847][0][1], None, '847', 'two single events assumed same object', tc)
        continue
    if koi == 1168:
        if i == 0: add(k, 'Uehara16', 525.02, None, None, 'interval of 2 events; EB-like per Uehara16', fit[1168][0][1], None, '1168', 'classified EB-like by Uehara16', tc)
        continue
    if koi in fit and len(fit[koi]) == 1 and i == 0:
        (P, lo, hi), rp = fit[koi][0]
        add(k, 'Uehara16', P, P-lo, P+hi, 'single transit: posterior estimate', rp, None, str(koi), (note + f'; Kepler-data minimum period {pmin:.0f} d' if pmin else note), tc)
    else:
        add(k, 'Uehara16', pmin, pmin, None, 'single transit: lower limit only', None, None, str(koi), note + f'; event {i+1} at this star', tc)

# ---- Foreman-Mackey+ 2016
t = open(S + '/dl_fm16/x/ms.tex', encoding='utf-8', errors='replace').read()
blk = re.search(r'label\{tab:catalog\}.*?\\startdata(.*?)\\enddata', t, flags=re.S).group(1)
for line in blk.split('\\\\'):
    c = [x.strip() for x in line.split('&')]
    k = kic_of(c[0]) if c else None
    if not k: continue
    P, lo, hi = val(c[4]); two = re.search(r'\{[^}]*c[^}]*\}', c[0].split('^')[-1]) is not None
    pr = clean(c[10]); prv = float(re.sub(r'\\times10\^\{(-?\d+)\}', r'e\1', pr))
    add(k, 'ForemanMackey16', P*365.25, (P-lo)*365.25, (P+hi)*365.25,
        'measured (2 transits)' if two else 'single transit: posterior estimate', val(c[6])[0]*RJ, None,
        clean(c[11]).split('/')[0] if len(c) > 11 else '', f'P(planet)={prv:g}' + ('; astrophysical false positive per FM16' if prv < 0.01 else ''), val(c[5])[0])

# ---- Herman+ 2019
h = rows(S + '/dl_herman19/x/param_tab.tex')
for r in h:
    k = kic_of(r[0])
    if not k: continue
    P, lo, hi = val(r[4]); two = 'd' in r[0].split('^')[-1] if '^' in r[0] else False
    fap = float(clean(r[8])); rj = val(r[5])[0]
    add(k, 'Herman19', P, P-lo, P+hi, 'measured (2 transits)' if two else 'single transit: posterior estimate', rj*RJ, None,
        clean(r[9]).split('/')[0] if len(r) > 9 else '', f'FAP={fap:g}' + ('; likely false positive per Herman19 (FAP>=0.98)' if fap >= 0.98 else ''), val(r[3])[0])

# ---- Kawahara & Masuda 2019: clean sample (table.tex) and flagged sample (table_rm.tex)
for f, lab in (('table.tex', 'clean sample'), ('table_rm.tex', 'flagged sample (KM19 consider these doubtful or non-planetary)')):
    for r in rows(S + '/dl_km19src/x/' + f, start=r'\\startdata', end=r'\\enddata'):
        k = kic_of(r[0])
        if not k or len(r) < 8: continue
        P, lo, hi = val(r[7]); precise = (lo is not None and lo/P < 1e-3)
        fl = r[0].split('^', 1)[1] if '^' in r[0] else ''
        notes = [lab]
        if 'square' in fl: notes.append('flat-bottomed transit')
        if re.search(r'\{[^}]*\bab\b|ab\}', fl): notes.append('AO binary (Berger+18)')
        elif re.search(r'[^a]b\}|\{b\}', fl): notes.append('photometric binary (Berger+18)')
        add(k, 'KawaharaMasuda19', P, P-lo, P+hi, 'measured (>=2 transits)' if precise else 'single transit: posterior estimate',
            val(r[5])[0], val(r[3])[0], re.sub(r'[^0-9].*', '', clean(r[1]).replace('\\nodata', '')), '; '.join(notes), val(r[6])[0])

# ---- Hansen & Dittmann 2026 (AJ 172, 164): four candidates, values read from the paper text
for k, P, lo, hi, kind, rp, m, name, t0 in (
    (12406749, 777.78, 777.77, 777.80, 'measured (2 transits)', 3.55, 0.818, 'Kepler-1752.02', 746.55),
    (5113822, 505.495, 505.491, 505.499, 'measured (2 transits)', 2.74, 0.976, 'Kepler-199.03', 453.14),
    (4067925, 342.0, 342.0, None, 'single transit: lower limit only', 4.81, 0.775, 'Kepler-1897.02', 1250.11),
    (5005121, 544.0, 544.0, None, 'single transit: lower limit only', 3.25, 1.030, 'Kepler-1811.02', 554.44)):
    add(k, 'HansenDittmann26', P, lo, hi, kind, rp, m, '', name, t0)

# ---- write long table
with open(OUT + '/candidates_long.csv', 'w', newline='') as f:
    wr = csv.DictWriter(f, fieldnames=list(C[0].keys())); wr.writeheader()
    for c in sorted(C, key=lambda c: (c['kic'], c['source'])): wr.writerow({k: ('' if v is None else (round(v, 4) if isinstance(v, float) else v)) for k, v in c.items()})

# ---- merge by KIC
PRI = ['KawaharaMasuda19', 'Herman19', 'ForemanMackey16', 'Wang15', 'Uehara16', 'HansenDittmann26']
ORDER = ['Wang15', 'Uehara16', 'ForemanMackey16', 'KawaharaMasuda19', 'Herman19', 'HansenDittmann26']
by = defaultdict(list)
for c in C: by[c['kic']].append(c)
M = []
for k in sorted(by):
    cs = by[k]; srcs = [s for s in ORDER if any(c['source'] == s for c in cs)]
    best = [c for c in cs if c['source'] == [s for s in PRI if s in srcs][0]]
    # several signals in the adopted paper: keep the longest-period one as the adopted candidate
    a = max(best, key=lambda c: c['period_d'] or 0)
    ms = next((c['mstar_msun'] for s in ['KawaharaMasuda19', 'HansenDittmann26', 'Wang15'] for c in cs if c['source'] == s and c['mstar_msun']), None)
    msrc = next((s for s in ['KawaharaMasuda19', 'HansenDittmann26', 'Wang15'] for c in cs if c['source'] == s and c['mstar_msun']), '')
    row = OrderedDict(kic=k, n_lists=len(srcs), lists=';'.join(srcs), n_signals=len({(c['source'], round(c['period_d'] or 0)) for c in cs}),
                      adopted_period_d=a['period_d'], adopted_period_lo_d=a['period_lo_d'], adopted_period_hi_d=a['period_hi_d'],
                      adopted_period_kind=a['period_kind'], adopted_from=a['source'], adopted_rp_rearth=a['rp_rearth'],
                      mstar_msun=ms, mstar_from=msrc)
    for s in ORDER:
        ps = sorted({round(c['period_d'], 2) for c in cs if c['source'] == s and c['period_d']})
        row['P_' + s] = '|'.join(f'{p:g}' for p in ps)
    row['koi'] = next((c['koi'] for c in cs if c['koi']), '')
    if NOT_TABLED in a['note']: row['adopted_from'] = 'KOI table (Wang15 gives no period)'
    row['notes'] = ' || '.join(sorted({f"{c['source']}: {re.sub(chr(10), ' ', c['note'])}" for c in cs if c['note'].strip()}))
    M.append(row)
with open(OUT + '/stars_merged.csv', 'w', newline='') as f:
    wr = csv.DictWriter(f, fieldnames=list(M[0].keys())); wr.writeheader()
    for r in M: wr.writerow({k: ('' if v is None else (round(v, 4) if isinstance(v, float) else v)) for k, v in r.items()})

from collections import Counter
print('signals per paper:', dict(Counter(c['source'] for c in C)))
print('stars per paper:  ', {s: len({c['kic'] for c in C if c['source'] == s}) for s in ORDER})
print('unique KIC:', len(M), '| in >=2 lists:', sum(r['n_lists'] >= 2 for r in M), '| in >=3:', sum(r['n_lists'] >= 3 for r in M))
print('stars lacking a literature stellar mass:', sum(r['mstar_msun'] is None for r in M))
print('adopted period kind:', dict(Counter(r['adopted_period_kind'].split(':')[0].split('(')[0].strip() for r in M)))

# ---- rows extracted per paper against the count each paper states (stated counts read from the paper texts)
STATED = OrderedDict([
    ('Wang15', (41, '"41 long-period planet candidates in 38 systems" (17 one-transit, 14 two-transit, 10 three-or-more)')),
    ('Uehara16', (28, '"28 STEs [single transit events] we identified in 24 KOIs"')),
    ('ForemanMackey16', (16, '"16 long-period exoplanet candidates"')),
    ('KawaharaMasuda19', (67, '"clean sample consists of 67 planet candidates" (66 stars); the flagged table is given without a stated count')),
    ('Herman19', (19, '"we detect 19 planet candidates ... we are left with 15 likely candidates"')),
    ('HansenDittmann26', (4, '"Four New Planet Candidates"'))])
EXPLAIN = {'Wang15': 'rows: the two-transit table has 15 rows and the paper counts KIC 10525077 once (its source notes "minus 1 because of 10525077"). '
                     'stars: the three candidate tables hold 37 distinct stars; the count command kept in the paper source returns 38 because KIC 8540376 is typed '
                     'differently in two tables and is counted twice. The 38th star here is KIC 9214713 (KOI-422), which the paper has only in its stellar table and '
                     'its false-positive notes, with no candidate-table row; it is in this sample, flagged, with period, epoch and radius from the KOI table '
                     '(it is not counted in rows_extracted)',
           'Uehara16': 'KOI 847 and KOI 1168 each have two events in the table, merged here into one signal each',
           'KawaharaMasuda19': '67 clean-sample rows plus 23 flagged-sample rows'}
n_km_clean = sum(c['source'] == 'KawaharaMasuda19' and 'clean sample' in c['note'] for c in C)
with open(OUT + '/extraction_counts.csv', 'w', newline='') as f:
    wr = csv.writer(f); wr.writerow(['paper', 'rows_extracted', 'stars_extracted', 'count_stated_in_paper', 'difference', 'paper_statement', 'explanation'])
    print('\nrows extracted per paper against the count each paper states:')
    for s_, (n, quote) in STATED.items():
        got = sum(c['source'] == s_ and NOT_TABLED not in c['note'] for c in C); st = len({c['kic'] for c in C if c['source'] == s_})
        wr.writerow([s_, got, st, n, got - n, quote, EXPLAIN.get(s_, '')])
        print(f'  {s_:17s} extracted {got:3d} rows / {st:3d} stars | paper states {n:3d} | difference {got-n:+d}' + (f'  ({EXPLAIN[s_]})' if s_ in EXPLAIN else ''))
assert n_km_clean == 67, n_km_clean
assert sum(c['source'] == 'Wang15' and NOT_TABLED not in c['note'] for c in C) - 1 == 41 and sum(c['source'] == 'Uehara16' for c in C) + 2 == 28
