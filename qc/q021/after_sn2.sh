#!/bin/bash
# Run only after the SN2 transfer gate has ended or been recorded as unresolved.
set -eu
p=$LAB/raw/G3
for tag in probe A AB C; do
 if ! test -f "$p/$tag/data.json"; then
   python -u qc/q021/silicon.py "$tag" >> "$p/$tag.log" 2>&1
 fi
 if ! python - "$p/$tag/data.json" <<'PY'
import sys,json
d=json.load(open(sys.argv[1]))
print(d['job'],d['status'],d['logical'],d['physical'],d.get('final_gR'))
if d['job']=='G3/probe' and not d.get('consistent'):sys.exit(1)
if d['success'] or d['status'] in ('minimum','higher_index'):sys.exit(1)
if d.get('error') and d['status']!='BudgetExhausted':sys.exit(1)
PY
 then break; fi
done
