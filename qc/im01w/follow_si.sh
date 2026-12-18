set -eu
r=$LAB/raw
p=qc/im01w/inputs
python - <<'PY'
import os,time,json
from pathlib import Path
r=Path(os.environ['LAB'])/'raw'
for n in (590,974):
 f=r/f'SiOH4_{n}'/'data.json'
 while not f.exists() or json.loads(f.read_text())['status']!='vertical':
    time.sleep(15)
PY
for n in 590 974; do cp "$r/SiOH4_$n/data.json" "$LAB/tables/IM01W_SiOH4_$n.json"; done
bash "$LAB/send" "$LAB"/tables/IM01W_SiOH4_*.json "$p"/SiOH4_{974,refine}.inp
./adts-im01 "$p/SiOH4_refine.inp" --out "$r/SiOH4_refine" >"$r/SiOH4_refine.log" 2>&1
