import sys, re, xml.etree.ElementTree as ET
root = ET.parse(sys.argv[1]).getroot(); strip = lambda t: t.split('}')[-1]
want = {}
for a in sys.argv[2:]:
    t, c = a.split(':'); want.setdefault('gaiadr4.' + t, set()).update(c.split(','))
for tab in root.iter():
    if strip(tab.tag) != 'table': continue
    name = next((ch.text for ch in tab if strip(ch.tag) == 'name'), None)
    if name not in want: continue
    for ch in tab:
        if strip(ch.tag) == 'column':
            d = {strip(x.tag): (x.text or '').strip() for x in ch}
            if d.get('name') in want[name]: print(f"[{name}.{d['name']}] {re.sub(r'\s+', ' ', d.get('description', ''))}\n")
