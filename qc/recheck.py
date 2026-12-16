#!/usr/bin/env python3
"""Recompute historical metrics; never count archived results as new executions."""
import json
from pathlib import Path
import run

def main():
    cat=run.verify(); results=[]; d={}
    for c in cat['cases']:
        p=run.Q/'historical'/f"{c['id']}.summary.json"
        if not p.exists():continue
        d[c['id']]=run.read(p);f,m=run.assert_case(c,d[c['id']],d[c['id']]['exit_code'],False)
        results.append(dict(id=c['id'],status='FAIL' if f else 'PASS',metrics=m,failures=f))
    for group in cat['angular_groups']:
        v=[run.rotation(d[group[0]],d[i]) for i in group[1:]]
        results.append(dict(group=group,status='PASS' if max(v)<=cat['angular_tol'] else 'FAIL',max_errors_Eh_bohr=v))
    print(json.dumps(dict(scope='archived R30 records only, no new chemistry',results=results),indent=2,allow_nan=False))
    return 2 if any(r['status']=='FAIL' for r in results) else 0
if __name__=='__main__':raise SystemExit(main())
