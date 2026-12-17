#!/bin/bash
set -eu
p=$LAB/raw/G2
while ! test -f "$p/Cl.adts/Cl.summary.json"; do sleep 5; done
if ! python -c "import json;assert json.load(open('$p/Cl.adts/Cl.summary.json'))['exit_code']==0" 2>/dev/null; then
 export SN2_REF=ClT
 python qc/q021/recheck.py Cl 3 >$p/refusal.log
 if ! test -f $p/ClT.adts/ClT.summary.json; then
   opts=()
   if test -f $p/ClT.adts/.adts_work/ClT/job.json; then opts+=(--resume); fi
   python engine/R12/run_r314.py "$p/ClT.inp" "${opts[@]}" >>$p/ClT.log 2>&1
 fi
 python -c "import json;assert json.load(open('$p/ClT.adts/ClT.summary.json'))['exit_code']==0"
else
 export SN2_REF=Cl
fi
echo "$SN2_REF" >$p/active_reference
for seed in near hold; do
 for method in Q02 AB; do
 n=${seed}_${method}
 if ! test -f $p/$n/data.json; then
   count=$(cat "$p"/*.adts/*.energies.csv | grep -c SCF_CONVERGED)
   extras=$(find "$p" -name attempts.txt -exec cat {} + | wc -l)
   test $((count+extras+165+1)) -le 650 || exit 5
   python -u qc/q021/laboratory.py $seed $method >> $p/$n.log 2>&1
 fi
 python -c "import json;d=json.load(open('$p/$n/data.json'));print('$n',d['status']);assert 'error' not in d"
 done
done
