"""Bulk run, step 1: the archive filter.

Downloads NASA Exoplanet Archive's cumulative KOI table, writes the unique star positions
to one VOTable, uploads it to the Gaia archive and joins it on the server to the Gaia DR4
orbit, velocity-orbit and eclipsing-binary tables. Prints only the count of Kepler stars
that come back, by table, and writes a small count table.

usage: python3 -I scripts/archive_filter.py <repo_root>

Downloads and query results go under <repo_root>/cache/archive_filter/ (ignored by git).
Every step is skipped if its result is already saved, so a rerun works offline.
The count table goes to <repo_root>/archive_filter_counts.csv, and copies of the three
match tables (small; needed for review) to <repo_root>/archive_filter_matches/.

Match rule: any Gaia DR4 source within RADIUS_DEG (5 arcsec, as in the 113-star run) of the
KOI table's KIC position, so a neighbour inside 5 arcsec counts (sep_arcsec is kept in
the cached results). Counts are of distinct Kepler stars (kepid), not of rows.

How the join is made to fit the archive's limits. Anonymous Gaia queries are cancelled after
about 56 s, and a cone join of 8,000 positions against all of gaia_source does not finish in
that time. So each table is first cut to the sky around the KOI stars by source_id ranges
(a Gaia source_id holds the HEALPix level-12 nested pixel: source_id >> 35), and only then
joined to the uploaded positions. The ranges are the level-6 pixels that hold any KOI star
or any point 6 arcsec from one. One job per table, each with the same uploaded VOTable
(an anonymous TAP upload is attached to a single job).
All three tables are matched through gaia_source positions, joined on source_id:
rvs_two_body_orbit and vari_eclipsing_binary carry no ra/dec, and in nss_two_body_orbit the
spectroscopic-only rows (SB1, SB2 and others) have ra/dec NULL. Until 7 December 2026 the orbit
table was matched on its own ra/dec, which dropped those rows (notes/bulk-tier3.md, gaps); the
first run's orbit matches are kept as archive_filter_matches/match_orbit_v1.csv.
"""
import csv, math, os, sys, time, urllib.parse, urllib.request, urllib.error, uuid

ROOT = os.path.abspath(sys.argv[1])
C = os.path.join(ROOT, 'cache', 'archive_filter')
os.makedirs(C, exist_ok=True)
GAIA = 'https://gea.esac.esa.int/tap-server/tap/async'
NEA = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
RADIUS_DEG = 5 / 3600
HPX_ORDER = 6       # HEALPix level of the source_id ranges
HPX_MARGIN_DEG = 6 / 3600

# Gaia DR4 tables joined on the server: label -> table.
TABLES = {
    'orbit': 'gaiadr4.nss_two_body_orbit',          # two-body orbits of all solution types
    'velocity_orbit': 'gaiadr4.rvs_two_body_orbit',  # orbits from RVS epoch velocities
    'eclipsing_binary': 'gaiadr4.vari_eclipsing_binary',
}

KOI_COLS = ('kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_score,'
            'koi_fpflag_nt,koi_fpflag_ss,koi_fpflag_co,koi_fpflag_ec,koi_period,koi_period_err1,'
            'koi_period_err2,koi_time0bk,koi_time0bk_err1,koi_time0bk_err2,koi_duration,koi_depth,'
            'koi_prad,koi_impact,koi_ror,koi_num_transits,koi_model_snr,koi_vet_date,koi_disp_prov,'
            'ra,dec,koi_kepmag,koi_steff,koi_slogg,koi_srad,koi_smass')


def fetch(url, data=None, headers=None, timeout=120):
    req = urllib.request.Request(url, data=data, headers=headers or {})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.status, r.headers, r.read()


def koi_table():
    out = os.path.join(C, 'nea_cumulative_koi.csv')
    if not os.path.exists(out):
        q = urllib.parse.urlencode({'query': f'select {KOI_COLS} from cumulative', 'format': 'csv'})
        st, _, body = fetch(NEA + '?' + q, timeout=300)
        if st != 200 or not body.startswith(b'kepid'):
            sys.exit(f'FAIL KOI download http={st} {body[:300]!r}')
        open(out + '.tmp', 'wb').write(body); os.replace(out + '.tmp', out)
    return list(csv.DictReader(open(out)))


def star_votable(rows):
    """One row per Kepler star (kepid) with its KIC position from the KOI table."""
    out = os.path.join(C, 'koi_stars.vot')
    stars = {}
    for r in rows:
        stars.setdefault(int(r['kepid']), (float(r['ra']), float(r['dec'])))
    with open(out, 'w') as f:
        f.write('<?xml version="1.0"?>\n<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">'
                '<RESOURCE><TABLE>\n<FIELD name="kepid" datatype="long"/>'
                '<FIELD name="kra" datatype="double" unit="deg"/><FIELD name="kdec" datatype="double" unit="deg"/>\n'
                '<DATA><TABLEDATA>\n')
        for k in sorted(stars):
            f.write(f'<TR><TD>{k}</TD><TD>{stars[k][0]!r}</TD><TD>{stars[k][1]!r}</TD></TR>\n')
        f.write('</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>\n')
    return out, stars


def multipart(fields, files):
    b = uuid.uuid4().hex
    parts = []
    for k, v in fields.items():
        parts.append(f'--{b}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n'.encode())
    for k, (fn, data, ctype) in files.items():
        parts.append(f'--{b}\r\nContent-Disposition: form-data; name="{k}"; filename="{fn}"\r\n'
                     f'Content-Type: {ctype}\r\n\r\n'.encode() + data + b'\r\n')
    parts.append(f'--{b}--\r\n'.encode())
    return b''.join(parts), f'multipart/form-data; boundary={b}'


def gaia_async(name, adql, upload=None, wait=1800):
    """Run one asynchronous Gaia TAP job; result saved as cache/archive_filter/<name>.csv. Resumable."""
    out = os.path.join(C, name + '.csv'); jobf = os.path.join(C, name + '.job')
    if os.path.exists(out):
        return out
    url = open(jobf).read().strip() if os.path.exists(jobf) else None
    if not url:
        fields = {'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'PHASE': 'RUN', 'QUERY': adql}
        files = {}
        if upload:
            fields['UPLOAD'] = 'up,param:up'
            files['up'] = ('up.vot', open(upload, 'rb').read(), 'application/x-votable+xml')
        body, ctype = multipart(fields, files)
        req = urllib.request.Request(GAIA, data=body, headers={'Content-Type': ctype})
        opener = urllib.request.build_opener(NoRedirect)
        try:
            r = opener.open(req, timeout=300); loc = r.headers.get('Location')
        except urllib.error.HTTPError as e:
            loc = e.headers.get('Location')
            if e.code not in (302, 303) or not loc:
                sys.exit(f'FAIL submit {name} http={e.code} {e.read()[:400]!r}')
        open(jobf, 'w').write(loc); url = loc
    t0 = time.time()
    while True:
        phase = fetch(url + '/phase', timeout=60)[2].decode().strip()
        if phase == 'COMPLETED':
            break
        if phase in ('ERROR', 'ABORTED'):
            err = fetch(url + '/error', timeout=60)[2].decode(errors='replace')
            os.remove(jobf); sys.exit(f'FAIL {name} {phase}: ...{err[-700:]}')
        if time.time() - t0 > wait:
            sys.exit(f'WAIT {name}: job still {phase} at {url}; rerun later to collect it')
        time.sleep(10)
    st, _, data = fetch(url + '/results/result', timeout=600)
    if st != 200 or data[:5].lower() in (b'<?xml', b'<html'):
        sys.exit(f'FAIL fetch {name} http={st} {data[:300]!r}')
    open(out + '.tmp', 'wb').write(data); os.replace(out + '.tmp', out)
    return out


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *a, **k):
        return None


def ang2pix_nest(order, ra_deg, dec_deg):
    """HEALPix nested pixel index (standard algorithm). Checked against source_id >> 35
    at level 12 for the 113 stars of gaia_queries/full_match.csv: 113 of 113."""
    nside = 1 << order
    z = math.sin(math.radians(dec_deg)); za = abs(z)
    tt = (math.radians(ra_deg) % (2 * math.pi)) * 2 / math.pi
    if za <= 2 / 3:
        t1 = nside * (0.5 + tt); t2 = nside * z * 0.75
        jp = int(t1 - t2); jm = int(t1 + t2)
        ifp = jp // nside; ifm = jm // nside
        face = (ifp | 4) if ifp == ifm else (ifp if ifp < ifm else ifm + 8)
        ix = jm & (nside - 1); iy = nside - (jp & (nside - 1)) - 1
    else:
        ntt = min(3, int(tt)); tp = tt - ntt
        tmp = nside * math.sqrt(3 * (1 - za))
        jp = min(int(tp * tmp), nside - 1); jm = min(int((1 - tp) * tmp), nside - 1)
        if z >= 0:
            face, ix, iy = ntt, nside - jm - 1, nside - jp - 1
        else:
            face, ix, iy = ntt + 8, jp, jm
    p = 0
    for b in range(order):
        p |= ((ix >> b) & 1) << (2 * b) | ((iy >> b) & 1) << (2 * b + 1)
    return face * nside * nside + p


def source_id_ranges(stars, order=None):
    """source_id ranges of the level-`order` (default HPX_ORDER) pixels holding each star or a point
    HPX_MARGIN_DEG from it (16 points round a circle), merged where contiguous."""
    order = HPX_ORDER if order is None else order
    pix = set()
    for ra, dec in stars.values():
        pix.add(ang2pix_nest(order, ra, dec))
        for k in range(16):
            a = 2 * math.pi * k / 16
            pix.add(ang2pix_nest(order, ra + HPX_MARGIN_DEG * math.sin(a) / math.cos(math.radians(dec)),
                                 dec + HPX_MARGIN_DEG * math.cos(a)))
    runs = []
    for p in sorted(pix):
        if runs and p == runs[-1][1] + 1:
            runs[-1][1] = p
        else:
            runs.append([p, p])
    shift = 35 + 2 * (12 - order)
    return [(lo << shift, ((hi + 1) << shift) - 1) for lo, hi in runs], len(pix)


def main():
    rows = koi_table()
    vot, stars = star_votable(rows)
    print(f'KOI rows {len(rows)} | Kepler stars uploaded {len(stars)}')
    ranges, npix = source_id_ranges(stars)
    print(f'sky cut: {npix} level-{HPX_ORDER} HEALPix pixels in {len(ranges)} source_id ranges')
    rng = lambda col: '(' + ' OR '.join(f'{col} BETWEEN {lo} AND {hi}' for lo, hi in ranges) + ')'
    cone = lambda t: (f"1=CONTAINS(POINT('ICRS', {t}.ra, {t}.dec), CIRCLE('ICRS', u.kra, u.kdec, {RADIUS_DEG!r}))")
    sep = lambda t: f"DISTANCE(POINT('ICRS', {t}.ra, {t}.dec), POINT('ICRS', u.kra, u.kdec)) * 3600 AS sep_arcsec"
    queries = {
        'orbit': (f"SELECT u.kepid, t.source_id, {sep('g')}, t.solution_type, t.period, t.period_error "
                  f"FROM tap_upload.up AS u JOIN gaiadr4.gaia_source AS g ON {cone('g')} "
                  f"JOIN {TABLES['orbit']} AS t ON t.source_id = g.source_id "
                  f"WHERE {rng('t.source_id')} AND {rng('g.source_id')}"),
        'velocity_orbit': (f"SELECT u.kepid, t.source_id, {sep('g')}, t.period, t.period_error "
                           f"FROM tap_upload.up AS u JOIN gaiadr4.gaia_source AS g ON {cone('g')} "
                           f"JOIN {TABLES['velocity_orbit']} AS t ON t.source_id = g.source_id "
                           f"WHERE {rng('t.source_id')} AND {rng('g.source_id')}"),
        'eclipsing_binary': (f"SELECT u.kepid, t.source_id, {sep('g')}, t.frequency, t.frequency_error "
                             f"FROM tap_upload.up AS u JOIN gaiadr4.gaia_source AS g ON {cone('g')} "
                             f"JOIN {TABLES['eclipsing_binary']} AS t ON t.source_id = g.source_id "
                             f"WHERE {rng('t.source_id')} AND {rng('g.source_id')}"),
    }
    mdir = os.path.join(ROOT, 'archive_filter_matches'); os.makedirs(mdir, exist_ok=True)
    res = {}
    for label, q in queries.items():
        src = gaia_async('match_' + label, q, upload=vot)
        data = open(src, 'rb').read()
        open(os.path.join(mdir, f'match_{label}.csv'), 'wb').write(data)
        res[label] = list(csv.DictReader(open(src)))
    found = {label: {int(r['kepid']) for r in res[label]} for label in TABLES}
    found['any'] = set().union(*found.values())
    gtab = dict(TABLES, any='union of the three')

    # Best KOI disposition per star: CONFIRMED over CANDIDATE over FALSE POSITIVE.
    rank = {'CONFIRMED': 0, 'CANDIDATE': 1, 'FALSE POSITIVE': 2}
    best = {}
    for r in rows:
        k = int(r['kepid']); d = r['koi_disposition']
        if k not in best or rank[d] < rank[best[k]]:
            best[k] = d
    out = []  # (table, gaia_table, split, group, kepler_stars)
    for label in list(TABLES) + ['any']:
        out.append((label, gtab[label], 'all', 'all', len(found[label])))
    for d in rank:
        for label in list(TABLES) + ['any']:
            out.append((label, gtab[label], 'disposition', d, sum(best[k] == d for k in found[label])))
    sol = {}
    for r in res['orbit']:
        sol.setdefault(r['solution_type'], set()).add(int(r['kepid']))
    for st in sorted(sol, key=lambda x: -len(sol[x])):
        out.append(('orbit', TABLES['orbit'], 'solution_type', st, len(sol[st])))
    out.append(('uploaded', 'cumulative KOI table, distinct kepid', 'all', 'all', len(stars)))
    for d in rank:
        out.append(('uploaded', 'cumulative KOI table, distinct kepid', 'disposition', d, sum(v == d for v in best.values())))
    with open(os.path.join(ROOT, 'archive_filter_counts.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['table', 'gaia_table', 'split', 'group', 'kepler_stars'])
        w.writerows(out)

    labels = list(TABLES) + ['any', 'uploaded']
    cell = {(t, sp, g): n for t, _, sp, g, n in out}
    print(f"{'stars':18s}" + ''.join(f'{l:>18s}' for l in labels))
    for sp, g in [('all', 'all')] + [('disposition', d) for d in rank]:
        print(f'{g:18s}' + ''.join(f"{cell.get((l, sp, g), ''):>18}" for l in labels))
    print('orbit stars by solution_type (a star can have more than one):')
    for t, _, sp, g, n in out:
        if sp == 'solution_type':
            print(f'  {g:34s} {n:5d}')

if __name__ == '__main__':
    main()
