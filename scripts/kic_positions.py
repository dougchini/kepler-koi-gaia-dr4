"""Turn the MAST KIC lookup (one request for all stars) into kic_positions.csv and a VOTable for TAP upload.
usage: python3 -I kic_positions.py <mast_csv> <stars_merged.csv> <outdir>"""
import sys, csv
src, stars, out = sys.argv[1:4]
want = [int(r['kic']) for r in csv.DictReader(open(stars))]
rows = {}
for i, r in enumerate(csv.reader(open(src))):
    if i < 2 or not r or not r[0].strip().isdigit(): continue
    rows[int(r[0])] = dict(kic=int(r[0]), ra=float(r[1]), dec=float(r[2]), kepmag=float(r[5]) if r[5] else float('nan'))
missing = [k for k in want if k not in rows]
print('stars wanted', len(want), '| KIC positions found', len([k for k in want if k in rows]), '| missing', missing)
with open(out + '/kic_positions.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['kic', 'ra', 'dec', 'kepmag']); w.writeheader()
    for k in want:
        if k in rows: w.writerow(rows[k])
with open(out + '/kic_positions.vot', 'w') as f:
    f.write('<?xml version="1.0"?>\n<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE>\n'
            '<FIELD name="kic" datatype="long"/><FIELD name="kra" datatype="double" unit="deg"/><FIELD name="kdec" datatype="double" unit="deg"/>\n<DATA><TABLEDATA>\n')
    for k in want:
        if k in rows: f.write(f'<TR><TD>{k}</TD><TD>{rows[k]["ra"]}</TD><TD>{rows[k]["dec"]}</TD></TR>\n')
    f.write('</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>\n')
