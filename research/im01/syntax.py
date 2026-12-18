"""Small ADTS input adapter. Electronic keywords still belong to the native parser."""
from pathlib import Path
import shlex
TASKS={'full':'OPTTS-CONNECT','optts':'OPTTS','freq':'FREQ','connect':'CONNECT'}
def translate(path,override=None,*,r315=False):
    path=Path(path).resolve()
    lines=[];block=None;flags=[];seen=set();cfg={};many=[]
    for line in path.read_text().splitlines():
        a=shlex.split(line,comments=True)
        if not a:continue
        k=a[0].lower()
        if k=='!':
            if block or flags:raise ValueError('one task header expected')
            rest=[]
            for token in a[1:]:
                t=token.lower()
                if r315 and t=='adts-solv(water-sc02)':
                    if sum(v.lower().startswith('adts-solv(') for v in a)!=1:
                        raise ValueError('SC02 cannot be combined with a second solvent')
                    cfg['solvent']='SC02-G'
                    rest.append('ADTS-SOLV(Water-GC2)')
                elif r315 and t=='engrad':flags.append(t)
                elif t in ('optts','freq','numfreq','irc','connect','optts-connect'):
                    flags.append({'numfreq':'freq','connect':'irc'}.get(t,t))
                elif t=='tightscf':
                    if 'scf_residual_tol' in cfg:raise ValueError('duplicate TightSCF')
                    cfg['scf_residual_tol']=1.e-11
                else:rest.append(token)
            if (not flags or len(set(flags))!=len(flags) or
                ('optts-connect' in flags and len(flags)>1)):
                raise ValueError('use OptTS [Freq] [IRC], Freq or IRC')
            task=('full' if 'optts-connect' in flags or {'optts','irc'}<=set(flags) else
                  'optts' if 'optts' in flags else 'connect' if 'irc' in flags else 'freq')
            if 'engrad' in flags:
                if flags!=['engrad']:raise ValueError('ENGRAD is a standalone task')
                task='engrad'
            if override and override!=task:
                if flags!=['optts-connect']:raise ValueError('conflicting task override')
                task=override
            lines.append(shlex.join(['!',*rest[:2],('ENGRAD' if task=='engrad' else TASKS[task]),*rest[2:]]).replace("'!'","!",1))
            continue
        if k.startswith('%') and k!='%maxcore':
            if block or len(a)!=1 or k in seen:raise ValueError('invalid or duplicate block '+k)
            block=k;seen.add(k)
            if k!='%irc':lines.append(k)
            continue
        if k=='end':
            if not block or len(a)!=1:raise ValueError('unexpected end')
            if block!='%irc':lines.append('end')
            block=None;continue
        if block in ('%geom','%irc'):
            if len(a)!=2:raise ValueError('one setting per line')
            val=a[1].lower()
            if block=='%irc' or k in ('calc_hess','numhess','recalc_hess','branch_maxiter'):
                if block=='%irc' and k not in ('maxiter','direction','inithess'):
                    raise ValueError('unsupported IRC key (external Hessians are not trusted): '+k)
                key='irc_steps' if k in ('maxiter','branch_maxiter') else k
                if key in cfg:raise ValueError('duplicate '+key)
                if key in ('irc_steps','recalc_hess'):
                    val=int(val)
                    if val<1:raise ValueError(key+' must be positive')
                elif val!={'direction':'both','inithess':'calc','numhess':'true','calc_hess':'true'}[key]:
                    raise ValueError('unsupported '+line+' (use --from-ts for a native restart)')
                cfg[key]=val
                continue
            if k=='maxiter':a[0]='geom_maxiter'
        if block=='%geom' and k=='seed':
            many.append(str((path.parent/a[1]).resolve()));continue
        if (k=='*' and len(a)==5 and a[1].lower()=='xyzfile') or k in ('masses_file','basis_file','radii_file','nonpolar_file'):
            a[-1]=str((path.parent/a[-1]).resolve())
        lines.append("*" if a==["*"] else shlex.join(a))
    if block or not flags:raise ValueError('missing task or unterminated block')
    if '%irc' in seen and task not in ('full','connect'):raise ValueError('missing IRC task')
    if len(set(many))!=len(many):raise ValueError("duplicate Seed")
    if ('recalc_hess' in cfg or 'calc_hess' in cfg or many) and task not in ('optts','full'):
        raise ValueError('optimization settings require OptTS')
    return '\n'.join(lines)+'\n',task,cfg,many
