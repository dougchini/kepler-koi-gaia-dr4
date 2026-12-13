#!/bin/bash
# usage: gaq3.sh NAME "ADQL"  -- submit one asynchronous Gaia archive TAP job, wait up to ~4 min, save NAME.csv here
cd "$(dirname "${BASH_SOURCE[0]}")"; name="$1"
[ -s "$name.csv" ] && { echo "SKIP $name (saved)"; exit 0; }
hdr=$(curl -sS -m 60 -D - -o /dev/null "https://gea.esac.esa.int/tap-server/tap/async" \
  -F REQUEST=doQuery -F LANG=ADQL -F FORMAT=csv -F PHASE=RUN --form-string "QUERY=$2")
loc=$(echo "$hdr" | tr -d '\r' | grep -i '^location:' | head -1 | sed 's/^[Ll]ocation: *//')
[ -z "$loc" ] && { echo "FAIL submit $name: $(echo "$hdr" | head -1)"; exit 1; }
echo "$2" > "$name.adql"; echo "$loc" > "$name.job"
for i in $(seq 1 48); do
  ph=$(curl -sS -m 20 "$loc/phase"); [ "$ph" = COMPLETED ] && break
  if [ "$ph" = ERROR ] || [ "$ph" = ABORTED ]; then curl -sS -m 20 "$loc/error" | sed 's/<[^>]*>/ /g' | tr -s ' \n' ' '; echo; exit 2; fi
  sleep 5
done
[ "$ph" = COMPLETED ] || { echo "PENDING $name $loc"; exit 3; }
curl -sS -L -m 60 -o "$name.csv" "$loc/results/result" && echo "OK $name rows=$(( $(wc -l < "$name.csv") - 1 ))"
