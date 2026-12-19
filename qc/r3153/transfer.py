from jobs3153 import *
from input_r27 import read_xyz
def transfer(name):
    meta={}
    tight=True
    aq=False
    q=0
    if name=='SN2':
        d=native.driver.parse(root/'qc/sc01/inputs/SN2_HF_974.inp')
        e,x,q=d['elements'],d['geometry'],-1
        cap=108
    elif name=='AlOH':
        e=['Al','O','H']
        x=read('/workspace/IM01_lab/raw/transfer/AlOH_bdf/data.json')['result']['x']
        cap=52;tight=False
    elif name=='SiH2O':
        e=['Si','O','H','H']
        x=read('/workspace/W_lab/raw/SiH2O_evd_path/result.json')['x']
        aq=True;cap=52
    else:
        e=['Si']+['O','H']*4;tight=False
        if name=='SiOH4':
            x=read('/workspace/IM01_lab/raw/bridge/SiOH4_center/data.json')['result']['x']
            cap=104
        elif name=='SiOH4W':
            x=read('/workspace/W_lab/raw/SiOH4_refine/result.json')['optimization']['x']
            cap=10;aq=True
        else:raise ValueError(name)
    tag='G3_'+name
    design(tag,e,x,cap,water=aq,tight=tight,q=q)
    job(tag,'ADV')
    t=read(raw/(tag+'_ADV')/'timing.json')
    event(tag,f"{tag} {t['status']}, {t['Egs']} E/g, sem lançamento IRC.")
if __name__=='__main__':
    for name in sys.argv[1:]:transfer(name)
