from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'R10'))
import bootstrap_r10
sys.path.insert(0,str(ROOT))
