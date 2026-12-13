#!/bin/bash
# usage: gaia_doc_get.sh RELATIVE_PATH NAME -- fetch ONE Gaia DR4 documentation page (one request, 55 s cap) into
# gaia_queries/doc_pages/NAME.html and a plain-text extract NAME.txt (main content, tags stripped, MathML kept as its text).
# Resumable: does nothing if NAME.html is already saved.
D="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"/gaia_queries/doc_pages; mkdir -p "$D"
if [ -s "$D/$2.html" ]; then echo "SKIP $2: already saved"; exit 0; fi
code=$(curl -sS -m 55 -o "$D/$2.html" -w "%{http_code}" "https://gea.esac.esa.int/archive/documentation/GDR4/$1")
if [ "$code" != "200" ]; then echo "FAIL http=$code $1"; rm -f "$D/$2.html"; exit 1; fi
python3 -I -c "
import re,sys,html
s=open(sys.argv[1],errors='replace').read()
m=re.search(r'<main.*?</main>|<article.*?</article>',s,flags=re.S); s=m.group(0) if m else s
s=re.sub(r'<script.*?</script>|<style.*?</style>','',s,flags=re.S)
s=re.sub(r'<annotation encoding=\"application/x-tex\">(.*?)</annotation>',r' [\$\1\$] ',s,flags=re.S)
s=re.sub(r'<math.*?</math>',lambda m: ' '.join(re.findall(r'\[\\\$.*?\\\$\]',m.group(0),flags=re.S)) or m.group(0),s,flags=re.S)
s=re.sub(r'<(br|/p|/div|/li|/tr|/h\d|/dt|/dd)[^>]*>','\n',s); s=html.unescape(re.sub(r'<[^>]+>',' ',s))
s=re.sub(r'[ \t]+',' ',s); s=re.sub(r'\n\s*\n+','\n',s)
open(sys.argv[2],'w').write('# source: https://gea.esac.esa.int/archive/documentation/GDR4/'+sys.argv[3]+'\n'+s)
" "$D/$2.html" "$D/$2.txt" "$1"
echo "OK $2: $(wc -c < "$D/$2.txt") chars of text"
