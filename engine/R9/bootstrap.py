from pathlib import Path
import sys,os
ROOT=Path(__file__).resolve().parent
for p in (ROOT,ROOT.parent/'R7_base',ROOT.parent/'ADTS_Motor_Integrado_v0.18',ROOT.parent/'ADTS_Motor_Integrado_v0.18'/'ADTS_Motor_Independente_v0.17'):
    sys.path.insert(0,str(p))
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1');os.environ.setdefault('NUMBA_NUM_THREADS','4')
