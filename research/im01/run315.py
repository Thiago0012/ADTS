"""Experimental CORE launcher. Historical launcher remains unchanged by default."""
from run import main
import sys
if __name__=='__main__':
    try:sys.exit(main(r315=True))
    except (ValueError,OSError,MemoryError,RuntimeError,ArithmeticError) as e:
        sys.exit('ADTS R31.5: '+str(e))
