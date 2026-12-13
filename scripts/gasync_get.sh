#!/bin/bash
# usage: gasync_get.sh NAME  -- check one asynchronous Gaia TAP job and, if it has finished, save its result (50 s cap)
Q="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"/gaia_queries; name="$1"
if [ -s "$Q/$name.csv" ]; then echo "SKIP $name: result already saved ($(( $(wc -l < "$Q/$name.csv") - 1 )) rows)"; exit 0; fi
url=$(cat "$Q/jobs/$name.url" 2>/dev/null); if [ -z "$url" ]; then echo "FAIL $name: no job submitted"; exit 1; fi
phase=$(curl -sS -m 20 "$url/phase" 2>"$Q/jobs/$name.err"); echo "phase=$phase"
if [ "$phase" = "ERROR" ] || [ "$phase" = "ABORTED" ]; then curl -sS -m 20 "$url/error" | sed -e 's/<[^>]*>/ /g' | tr -s ' \n' ' ' | cut -c1-400; echo; rm -f "$Q/jobs/$name.url"; exit 2; fi
[ "$phase" = "COMPLETED" ] || exit 3
code=$(curl -sS -L -m 28 -o "$Q/jobs/$name.tmp" -w "%{http_code}" "$url/results/result" 2>>"$Q/jobs/$name.err"); rc=$?
if [ $rc -ne 0 ] || [ "$code" != "200" ] || head -c 200 "$Q/jobs/$name.tmp" | grep -qi "<html\|<?xml"; then echo "FAIL fetch rc=$rc http=$code $(head -c 300 "$Q/jobs/$name.tmp")"; exit 4; fi
mv "$Q/jobs/$name.tmp" "$Q/$name.csv"; echo "OK rows=$(( $(wc -l < "$Q/$name.csv") - 1 )) -> $Q/$name.csv"
