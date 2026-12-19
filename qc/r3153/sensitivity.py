"""Post hoc budget sensitivity, not an extension of the primary sample."""
from jobs3153 import *
for prev in sorted(inputs.glob('G2p_*')):
    tag=prev.name.replace('G2p','G2s')
    p=inputs/tag;p.mkdir(exist_ok=True)
    spec=read(prev/'spec.json');spec.update(budget=96)
    save_json(p/'spec.json',spec)
    for f in ['job.inp','source.json']:
        (p/f).write_text((prev/f).read_text().replace('budget 64','budget 96'))
    for a in ('Q02','ADV'):
        job(tag,a,['--resume-from',str(raw/(prev.name+'_'+a))])
event('cap96','Sensibilidade pós-hoc a 96 E/g lógicas concluída. Reúso exato apenas por braço e mesmo protocolo. Não somar à amostra primária.')
