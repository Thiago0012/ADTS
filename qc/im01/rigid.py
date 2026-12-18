from candidate import *
import laboratory
laboratory.lab=raw/'controls'
if __name__=='__main__':
    for name,source,cap in [('trans','trans_relax',2350),('cis','cis_refresh',2500)]:
        src=raw/'torsion'/source
        if (raw/'torsion'/(name+'_ward')/'data.json').exists():continue
        if (src/'data.json').exists() and read(src/'data.json')['success']:continue
        # Freeze the available prefix before any reuse.
        snap=raw/'torsion'/('source_'+name)
        if not snap.exists():
            snap.mkdir()
            for f in (src/'checkpoint').glob('*.json'):
                if not f.name.endswith('.scf.json'):os.link(f,snap/f.name)
        candidate('torsion/'+name,cap,'_ward',[snap])
