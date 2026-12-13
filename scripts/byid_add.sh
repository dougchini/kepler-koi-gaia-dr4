#!/bin/bash
# usage: byid_add.sh SOURCE_ID TABLE [COLUMNS] [KEY]  -- submit one asynchronous Gaia DR4 job: rows of TABLE for one source added after the
# main run.  Fetch with gasync_get.sh add_<SOURCE_ID>_<TABLE>; results.py reads the result together with full_<TABLE>.csv
D="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; key="${4:-source_id}"; suffix=""; [ "$key" != "source_id" ] && suffix="_by_$key"
"$D/scripts/gasync_submit.sh" "add_$1_$2$suffix" "SELECT ${3:-*} FROM gaiadr4.$2 WHERE $key = $1"
