import sys, re, xml.etree.ElementTree as ET
src, outdir = sys.argv[1], sys.argv[2]
want = sys.argv[3:]
root = ET.parse(src).getroot()
def strip(t): return t.split('}')[-1]
for tab in root.iter():
    if strip(tab.tag) != 'table': continue
    name = None; cols = []
    for ch in tab:
        if strip(ch.tag) == 'name': name = ch.text
        if strip(ch.tag) == 'column':
            d = {strip(x.tag): (x.text or '').strip() for x in ch}
            cols.append(d)
    if name and name.startswith('gaiadr4.') and (not want or name.split('.')[1] in want):
        with open(f"{outdir}/schema_{name.split('.')[1]}.txt", 'w') as f:
            for c in cols:
                f.write(f"{c.get('name')}\t{c.get('unit','')}\t{re.sub(chr(10),' ',c.get('description',''))[:160]}\n")
        print(name, len(cols))
