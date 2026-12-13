#!/bin/bash
# Reproduces the VizieR lookups and the SDSS reachability probe for check 2 (run from this folder).
V=https://vizier.cfa.harvard.edu/viz-bin/asu-tsv
# APOGEE DR17 allStar (III/286/catalog), 5" cone on the Gaia DR3 position of KIC 9958387 -> APOGEE_ID
curl -sS -m 60 -o viz_apogee17_9958387.tsv "$V?-source=III/286/catalog&-c=294.7577052,%2B46.8310541&-c.rs=5&-out.all&-out.add=_r"
# Kounkel et al. 2021 (J/AJ/162/184, the APOGEE SB2 catalogue), all four tables, by ID and by 5" cone
for t in table1 table3 dr17samp tablea1; do
  curl -sS -m 60 -o viz_kounkel21_${t}_byid_9958387.tsv "$V?-source=J/AJ/162/184/$t&ID=2M19390184%2B4649520&-out.all"
  curl -sS -m 60 -o viz_kounkel21_${t}_9958387.tsv "$V?-source=J/AJ/162/184/$t&-c=294.7577052,%2B46.8310541&-c.rs=5&-out.all&-out.add=_r"
done
# positive controls: first row of table1, by ID and by cone
curl -sS -m 60 -o viz_kounkel21_table1_control_byid.tsv "$V?-source=J/AJ/162/184/table1&ID=2M13030323%2B4232237"
curl -sS -m 60 -o viz_kounkel21_table1_control.tsv "$V?-source=J/AJ/162/184/table1&-c=195.763498,%2B42.539932&-c.rs=5&-out.add=_r"
# Canas et al. 2023 (J/ApJS/265/50), table of the 28 KOI hosts with companions
curl -sS -m 60 -o viz_canas23_kois_9958387.tsv "$V?-source=J/ApJS/265/50/kois&KIC=9958387&-out.all"
# SDSS hosts (DR17 VAC files live on data.sdss.org/sas/dr17/...)
for u in https://data.sdss.org/sas/dr17/apogee/vac/ https://mirror.sdss.org/sas/dr17/ https://data.sdss5.org/sas/dr17/ \
         https://dr17.sdss.org/ https://skyserver.sdss.org/dr17/ https://www.sdss.org/dr17/ https://www.sdss4.org/dr17/; do
  echo "$(date -u +%FT%TZ) $u $(curl -sS -m 25 -o /dev/null -w 'http=%{http_code}' "$u" 2>&1 | tr '\n' ' ')"
done | tee sdss_probe.txt
