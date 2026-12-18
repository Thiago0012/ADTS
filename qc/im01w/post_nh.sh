set -eu
p=qc/im01w/inputs
r=$LAB/raw
t=$LAB/tables
python qc/im01w/audit.py NH3
cp "$r/NH3/result.json" "$t/IM01W_NH3_full.json"
bash "$LAB/send" "$t"/IM01W_NH3* "$t"/IM01W_{freq,opt}_audit.json
./adts-im01 "$p/irc.inp" --out "$r/irc" --resume-from "$r/NH3" --from-ts "$r/opt/ts.json" --replay-only >"$r/irc.log" 2>&1
python qc/im01w/audit.py irc
./adts-im01 "$p/duplicate.inp" --out "$r/duplicate" --resume-from "$r/NH3" --replay-only >"$r/duplicate.log" 2>&1
PYTHONPATH=qc/im01w python - <<'PY'
from audit import *
d=read(raw/'NH3/result.json')
stages={k:compare(d,read(raw/k/'result.json')) for k in ['opt','freq','irc']}
a=read(raw/'duplicate/result.json')
assert a['status']=='complete_seeds' and a['connected'] and len(a['jobs'])==2
assert [len(a['network'][x]) for x in ('saddles','nodes','edges')]==[1,2,1]
for name in ['duplicate','opt','freq','irc']:
    assert read(raw/name/'result.json')['accounting']['native_new_evaluations']==0
save_json(out/'IM01W_REPLAY.json',dict(stages=stages,jobs=a['jobs'],duplicate_network=a['network'],new=0))
PY
bash "$LAB/send" "$t"/IM01W_REPLAY.json "$t"/IM01W_irc_audit.json "$p"/{saddle,freq,irc,duplicate}.inp
