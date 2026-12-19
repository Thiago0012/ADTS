"""Conservative union: branches, local imports, recovery and fingerprint resources."""
from pathlib import Path
from collections import defaultdict
import ast,hashlib,json,sys,subprocess
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def audit(root):
    paths=[Path(s) for s in subprocess.check_output(['git','ls-tree','-r','--name-only','HEAD','--','engine','research'],cwd=root,text=True).splitlines()]
    byname=defaultdict(list)
    for p in paths:
        if p.suffix=='.py':byname[p.stem].append(p)
    todo='run315 run_r314 portfolio bridge sc02_profile coordinates reduced optts_metric_r314 r22_local_reference'.split()
    modules=set();edges={};external=set();lookups=[];used=set()
    while todo:
        name=todo.pop()
        if name in modules:continue
        modules.add(name)
        if name not in byname:
            if name not in sys.stdlib_module_names:external.add(name)
            continue
        for p in byname[name]:
            used.add(p);tree=ast.parse((root/p).read_text());imports=set()
            for n in ast.walk(tree):
                if isinstance(n,ast.Import):imports.update(a.name.split('.')[0] for a in n.names)
                if isinstance(n,ast.ImportFrom):imports.add(n.module.split('.')[0])
                if isinstance(n,ast.Call) and ast.unparse(n.func).split('.')[-1] in ('import_module','__import__','exec','eval','spec_from_file_location'):
                    lookups.append((str(p),n.lineno,ast.unparse(n)[:100]))
                    if n.args and isinstance(n.args[0],ast.Constant):imports.add(n.args[0].value)
                if isinstance(n,ast.Constant) and isinstance(n.value,str) and n.value.endswith('.py') and n.value[:-3] in byname:imports.add(n.value[:-3])
            todo.extend(imports);edges[str(p)]=sorted(imports)
    groups=defaultdict(list)
    allpaths=[Path(x) for x in subprocess.check_output(['git','ls-tree','-r','--name-only','HEAD'],cwd=root,text=True).splitlines() if not x.startswith('packaging/pd01/')]
    for p in allpaths:groups[sha(root/p)].append(str(p))
    return dict(edges=edges,external=sorted(external),dynamic=sorted(lookups),source_files=len(allpaths),source_bytes=sum((root/p).stat().st_size for p in allpaths),
        included={str(p):sha(root/p) for p in sorted(used)},excluded=[str(p) for p in paths if p not in used],duplicates=[q for q in groups.values() if len(q)>1])
if __name__=='__main__':
    result=audit(Path.cwd());Path(sys.argv[1]).write_text(json.dumps(result,indent=2))
    print(len(result['included']),result['external'],result['dynamic'])
