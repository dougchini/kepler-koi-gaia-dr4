#!/bin/bash
# usage: gasync_submit.sh NAME "ADQL" [UPLOAD_VOTABLE]  -- submit one asynchronous Gaia TAP job (50 s cap); job URL saved for gasync_get.sh
# Resumable: does nothing if the result file already exists, and does not resubmit a job that is still known.
Q="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"/gaia_queries; name="$1"
if [ -s "$Q/$name.csv" ]; then echo "SKIP $name: result already saved ($(( $(wc -l < "$Q/$name.csv") - 1 )) rows)"; exit 0; fi
if [ -s "$Q/jobs/$name.url" ]; then echo "SKIP $name: job already submitted $(cat "$Q/jobs/$name.url")"; exit 0; fi
args=(-F "REQUEST=doQuery" -F "LANG=ADQL" -F "FORMAT=csv" -F "PHASE=RUN" --form-string "QUERY=$2")
if [ -n "$3" ]; then args+=(-F "UPLOAD=up,param:up" -F "up=@$3;type=application/x-votable+xml"); fi
hdr=$(curl -sS -m 50 -D - -o "$Q/jobs/$name.submit" "https://gea.esac.esa.int/tap-server/tap/async" "${args[@]}" 2>"$Q/jobs/$name.err"); rc=$?
loc=$(echo "$hdr" | tr -d '\r' | grep -i '^location:' | head -1 | sed 's/^[Ll]ocation: *//')
code=$(echo "$hdr" | head -1 | tr -d '\r')
if [ $rc -ne 0 ] || [ -z "$loc" ]; then echo "FAIL $name rc=$rc $code $(cat "$Q/jobs/$name.err") $(sed -e 's/<[^>]*>/ /g' "$Q/jobs/$name.submit" | tr -s ' \n' ' ' | cut -c1-300)"; exit 1; fi
echo "$loc" > "$Q/jobs/$name.url"; echo "SUBMITTED $name -> $loc"
