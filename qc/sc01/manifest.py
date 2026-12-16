"""Snapshot the raw files and source inputs. Resolve self-reference after committing."""
import json,hashlib,platform,sys,subprocess,importlib.metadata
from pathlib import Path
from measure import checkpoint

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BASE = 'ebd389538895e831e98e63496a4b13b6b911921a'


def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1024**2),b''):
            h.update(chunk)
    return h.hexdigest()


def git(*args):
    return subprocess.check_output(['git','-C',str(REPO),*args],text=True).strip()


def entry(p,base):
    return dict(name=str(p.relative_to(base)),size=p.stat().st_size,sha256=sha(p))


def main():
    raw=Path(sys.argv[1]).resolve()
    dest=Path(sys.argv[2]).resolve()
    assert not REPO.is_relative_to(raw) and not raw.is_relative_to(REPO)
    files=sorted(f for f in raw.rglob('*') if f.is_file() and not set(f.relative_to(raw).parts)&
                 {'cache','__pycache__','scratch'} and not f.is_symlink())
    checks=[checkpoint(p)['key']
            for p in files if p.parent.name=='checkpoint' and p.suffix=='.json']
    entries=[entry(p,raw) for p in files]
    manifest=REPO/'SC01_MANIFEST.json'
    frozen=dest!=manifest
    if frozen:
        assert git('rev-parse','HEAD^')==BASE and not git('status','--porcelain')
        assert read_manifest(manifest)['raw']==entries
    else:
        assert git('rev-parse','HEAD')==BASE
    paths=git('diff','--name-only',BASE,'--').splitlines()
    source=[entry(REPO/name,REPO) for name in paths if name!='SC01_MANIFEST.json']
    result=dict(base=BASE,branch='research/astra-solv-r313',
        commit=git('rev-parse','HEAD') if frozen else 'self (git log -1 --format=%H -- SC01_MANIFEST.json)',
        overlay_sha256='d42ffee2c5b6f57935fd1f95b8c480c6851fc43d8a9c97a1f6c498d5950f5171',
        session='f5cad8b7-0858-4e2b-b040-9761587fd957',
        previous_evidence_sequences=[901,904,914,874],
        dependencies={k:importlib.metadata.version(k) for k in ['numpy','scipy','numba','llvmlite','threadpoolctl']},
        python=sys.version,platform=platform.platform(),cpu_quota=Path('/sys/fs/cgroup/cpu.max').read_text().strip(),
        memory_bytes=Path('/sys/fs/cgroup/memory.max').read_text().strip(),threads=2,
        commands=['bash qc/sc01/suite.sh "$OUTPUT" all',
                  'python qc/sc01/summarize.py "$OUTPUT" "$TABLES"',
                  'bash qc/sc01/suite.sh "$OUTPUT" smoke  # after selected checks only',
                  'python qc/sc01/summarize.py "$OUTPUT" "$TABLES"'],
        notes='Every source except this self-referential file is identified by the base or the diff. Raw paths relative to sc01_runs. Excludes JIT caches and scratch. Earlier variants preserved in pilot and fixed. Results include timestamps, paths and process-specific timings.',
        checked_checkpoints=len(checks),changed_files=source,raw=entries)
    dest.write_text(json.dumps(result,indent=1,ensure_ascii=False)+'\n')
    print('Files',len(source),len(entries),'checksums',len(checks))


def read_manifest(path):
    return json.loads(path.read_text())


if __name__=='__main__':
    main()
