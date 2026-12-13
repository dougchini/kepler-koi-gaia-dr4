#!/bin/bash
# usage: gq.sh "ADQL" outfile   -- one synchronous Gaia TAP query, 55 s cap, reports status
out="$2"
code=$(curl -sS -m 55 -o "$out" -w "%{http_code}" "https://gea.esac.esa.int/tap-server/tap/sync" \
  --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" \
  --data-urlencode "QUERY=$1" 2>"$out.err")
rc=$?
if [ $rc -ne 0 ]; then echo "FAIL curl rc=$rc $(cat "$out.err")"; exit 1; fi
if [ "$code" != "200" ] || head -c 200 "$out" | grep -qi "<html\|<?xml"; then
  echo "FAIL http=$code: $(sed -e 's/<style.*<\/style>//' -e 's/<[^>]*>/ /g' "$out" | tr -s ' \n' ' ' | grep -o 'Message:.\{0,200\}\|ERROR.\{0,200\}' | head -1)"; exit 2; fi
echo "OK http=$code rows=$(( $(wc -l < "$out") - 1 )) -> $out"
