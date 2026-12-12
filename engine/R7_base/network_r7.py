"""Assemble provisional nuclear connectivity graph from ADTS branch-relaxation jobs.
Does not certify IRC, electronic stability or physical correctness of PES.
No geometry/energy matching across protocols; fixed atom order is mandatory.
"""
import sys,json,argparse,heapq,hashlib,copy
from pathlib import Path
ROOT=Path(__file__).resolve().parent;sys.path.insert(0,str(ROOT.parent/'ADTS_Motor_Integrado_v0.18'/'ADTS_Motor_Independente_v0.17'))
import numpy as np
from paths_r7 import distance
K=627.509474

def valid(c,kind):
 return c.get('kind')==kind and c.get('stationary') is True and c.get('near_zero')==0 and c.get('index')==(0 if kind=='minimum' else 1) and np.isfinite(c.get('E',np.nan)) and np.isfinite(c.get('gradient_norm',np.nan)) and c['gradient_norm']<=1e-5

def assemble(paths,rmsd=.03,max_atom=.08,energy_tol=.10):
 if min(rmsd,max_atom,energy_tol)<=0:raise ValueError('Positive matching tolerances required')
 nodes=[];edges=[];excluded=[];pid=None;elements=None
 for path in paths:
  path=Path(path);raw=path.read_bytes();o=json.loads(raw);s=str(path);err=None
  if o.get('status')!='two_nuclear_minima_recovered' or not valid(o.get('classification',{}),'index1') or len(o.get('branches',[]))!=2:err='TS or branch minima not verified'
  elif not all(b.get('status')=='minimum_recovered' and valid(b.get('classification',{}),'minimum') and b['classification']['E']<o['classification']['E'] for b in o['branches']):err='Unconfirmed/non-downhill minimum'
  elif not o.get('protocol_id') or not o.get('elements'):err='Missing protocol identity'
  elif pid is not None and (o['protocol_id']!=pid or o['elements']!=elements):err='Incompatible electronic protocol or atom mapping'
  if err:excluded.append(dict(source=s,reason=err));continue
  pid=o['protocol_id'];elements=o['elements'];ids=[];previous_nodes=copy.deepcopy(nodes)
  for b in o['branches']:
   x=np.array(b['x']);E=b['classification']['E'];matches=[]
   for n in nodes:
    if all(distance(x,np.array(m['x']))[0]<=rmsd and distance(x,np.array(m['x']))[1]<=max_atom and abs(E-m['E'])*K<=energy_tol for m in n['members']):matches.append(n)
   if len(matches)>1:ids=[];excluded.append(dict(source=s,reason='Ambiguous common minimum; no edge added'));break
   if not matches:
    n=dict(id=f'M{len(nodes)+1:03}',members=[]);nodes.append(n)
   else:n=matches[0]
   n['members'].append(dict(x=x.tolist(),E=E,source=s,sign=b['sign']));ids.append(n['id'])
  if len(ids)!=2:nodes=previous_nodes;continue
  E=o['classification']['E'];x_ts=np.array(o['x']);duplicate=next((e for e in edges if sorted(e['ends'])==sorted(ids) and distance(x_ts,np.array(e['x_ts']))[0]<=.015 and distance(x_ts,np.array(e['x_ts']))[1]<=.04 and abs(E-e['E'])*K<=.05),None)
  if duplicate is not None:
   nodes=previous_nodes;duplicate.setdefault('duplicates',[]).append(dict(source=s,sha256=hashlib.sha256(raw).hexdigest()));continue
  edges.append(dict(id=f'TS{len(edges)+1:03}',source=s,sha256=hashlib.sha256(raw).hexdigest(),ends=ids,E=E,x_ts=x_ts.tolist(),barriers_kcal=[(E-b['classification']['E'])*K for b in o['branches']],electronic_stability=o.get('electronic_stability','not_checked'),self_edge=ids[0]==ids[1],status='provisional_nuclear_connectivity_not_IRC'))
 for n in nodes:n['E']=float(np.mean([m['E'] for m in n['members']]))
 # Minimax electronic bottleneck, not rates or free energy. Parallel edges retained.
 def best(a,b):
  best={a:(-float('inf'),[])};todo=[(-float('inf'),a,[])]
  while todo:
   c,u,history=heapq.heappop(todo)
   if c>best[u][0]:continue
   if u==b:return dict(nodes=[a]+[v[1] for v in history],edges=[v[0] for v in history],maximum_TS_E=c,barrier_from_start_kcal=(c-next(n['E'] for n in nodes if n['id']==a))*K)
   for e in edges:
    if u not in e['ends'] or e['self_edge']:continue
    v=e['ends'][1] if e['ends'][0]==u else e['ends'][0];k=max(c,e['E']);h=history+[(e['id'],v)]
    if v not in best or k<best[v][0]:best[v]=(k,h);heapq.heappush(todo,(k,v,h))
  return None
 paths_out=[dict(start=a['id'],end=b['id'],result=best(a['id'],b['id'])) for a in nodes for b in nodes if a['id']!=b['id']]
 return dict(protocol_id=pid,elements=elements,matching=dict(rmsd_A=rmsd,max_atom_A=max_atom,energy_kcal=energy_tol),nodes=nodes,edges=edges,excluded=excluded,paths=paths_out,warning='Provisional nuclear graph from two-sided relaxations, not certified IRC or kinetic network; fixed atom order; no permutation mapping.')

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('jobs',nargs='+');p.add_argument('--out',required=True);a=p.parse_args();o=assemble(a.jobs);d=Path(a.out);d.mkdir(parents=True,exist_ok=False);(d/'network.json').write_text(json.dumps(o,indent=2,allow_nan=False));(d/'network.tsv').write_text('ts\tfrom\tto\tbarrier_from_1_kcal\tbarrier_from_2_kcal\tstatus\n'+''.join(f"{e['id']}\t{e['ends'][0]}\t{e['ends'][1]}\t{e['barriers_kcal'][0]:.6f}\t{e['barriers_kcal'][1]:.6f}\t{e['status']}\n" for e in o['edges']));(d/'network.dot').write_text('graph ADTS {\n'+''.join(f'  {n["id"]};\n' for n in o['nodes'])+''.join(f'  {e["ends"][0]} -- {e["ends"][1]} [label="{e["id"]}"];\n' for e in o['edges'])+'}\n');print(len(o['nodes']),'minima',len(o['edges']),'provisional edges',len(o['excluded']),'excluded')
if __name__=='__main__':main()
