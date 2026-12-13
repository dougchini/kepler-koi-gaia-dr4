#!/bin/bash
# usage: byid_full.sh TABLE [COLUMNS] [KEY]  -- submit one async Gaia DR4 job: rows of TABLE for all matched source_ids (batched by source_id)
D="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; IDS=$(cat $D/gaia_queries/full_ids.txt); key="${3:-source_id}"
suffix=""; [ "$key" != "source_id" ] && suffix="_by_$key"
"$D/scripts/gasync_submit.sh" "full_$1$suffix" "SELECT ${2:-*} FROM gaiadr4.$1 WHERE $key IN ($IDS)"
