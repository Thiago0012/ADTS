"""Generate an external archive index and hashes of tracked Q02 sources."""
from campaign import *
import subprocess
def git(*args):return subprocess.check_output(['git',*args]).decode().strip()
def describe(f):return dict(sha256=sha(f),bytes=f.stat().st_size)
base='53fc3bb84385f4246747a324dc0a28c744c149ff'
science=sys.argv[1]
assert git('rev-parse',science+'^')==base
files=['engine/R12/'+k+'.py' for k in ['freq_r314','hess_r314','integrated_r314','irc_r314','optts_r314','native_dispatch_r314','run_r314','run_r314_driver','r22_local_reference','run_sc01']]
files.extend(git('ls-files','qc/q02').splitlines())
ext=lab/'archives'
manifest=dict(Q01=base,scientific_commit=science,branch=git('branch','--show-current'),
   session='168bc7a5-5bb6-4c7e-a03a-e6ebea207348',versions=read(here/'results/Q02_AUDIT.json')['fingerprint'],
   files={k:describe(Path(k)) for k in files if not k.endswith('Q02_MANIFEST.json')},
   external={f.name:describe(f) for f in sorted(ext.iterdir()) if f.is_file()},
   hashes_raw='Q02_SHA256SUMS.txt',raw_files=len((ext/'Q02_SHA256SUMS.txt').read_text().splitlines()),
   electronic_sets=len(read(here/'results/Q02_AUDIT.json')['electronic']),
   attachments=(raw/'G0/sources').read_text().splitlines(),audit='results/Q02_AUDIT.json',
   exclusions='Manifest itself and later Git receipt are identified by the final delivery receipt. The provisional CSV on Relay is superseded.')
(here/'Q02_MANIFEST.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
