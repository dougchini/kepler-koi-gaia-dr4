#!/bin/bash
# usage: doc.sh RELATIVE_PATH NAME -- fetch one Gaia DR4 documentation page and convert to plain text
d=/tmp/claude-0/s/981923601787/scratchpad/dl_doc
code=$(curl -sS -m 50 -o "$d/$2.html" -w "%{http_code}" "https://gea.esac.esa.int/archive/documentation/GDR4/$1")
python3 -I -c "
import re,sys,html
s=open(sys.argv[1],errors='replace').read()
m=re.search(r'<main.*?</main>|<article.*?</article>',s,flags=re.S)
s=m.group(0) if m else s
s=re.sub(r'<script.*?</script>|<style.*?</style>|<annotation.*?</annotation>','',s,flags=re.S)
s=re.sub(r'<(br|/p|/div|/li|/tr|/h\d|/dt|/dd)[^>]*>','\n',s); s=html.unescape(re.sub(r'<[^>]+>',' ',s))
s=re.sub(r'[ \t]+',' ',s); s=re.sub(r'\n\s*\n+','\n',s)
open(sys.argv[2],'w').write(s)
" "$d/$2.html" "$d/$2.txt"
echo "http=$code $(wc -c < "$d/$2.txt") chars -> $d/$2.txt"
