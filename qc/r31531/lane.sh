#!/bin/bash
set -eu
for case_arm in NH3:MR NH3:AB NH3:Q02 NH3:ADV cis:Q02 cis:ADV cis:MR cis:AB trans:AB trans:MR trans:ADV trans:Q02 HCN:ADV HCN:Q02 HCN:AB HCN:MR; do
    python qc/r31531/molecules.py "$case_arm"
    name=${case_arm%:*}
    if [ "$(find "$FAST/raw" -path "*/${name}_*/metrics.json"|wc -l)" = 4 ]; then
       grep "^$name " "$LAB/lane.log" | tail -4 >"$LAB/$name.event.msg"
       if [ -f "$LAB/send" ]; then bash "$LAB/send" "$LAB/$name.event.msg"; fi
    fi
done
