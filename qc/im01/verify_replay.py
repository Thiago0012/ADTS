"""Compare the released executable's zero-SCF replay with the recorded network."""
import json
import sys
from pathlib import Path

def read(path):
    return json.loads((path/'result.json').read_text())

def verify(reference, replay):
    for item in ('.', 'seed_00', 'seed_01'):
        old, new = read(reference/item), read(replay/item)
        if new['accounting']['native_new_evaluations'] != 0:
            raise ValueError('New SCF in replay')
        if item == '.':
            net = new['network']
            if (new['status'] != 'complete_seeds' or new['conflicts'] or
                len(net['saddles']) != 2 or len(net['edges']) != 2 or
                len(net['nodes']) != 2 or net['identity_ambiguities'] or
                any(sorted(e['ends']) != [0, 1] for e in net['edges'])):
                raise ValueError('Incomplete network')
        elif not (new['connected'] and new['local'] and new['audit']['supported']):
            raise ValueError('Unconfirmed connection')
        for record in (old, new):
            for field in ('seconds', 'peak_KiB', 'accounting'):
                record.pop(field, None)
            if 'optimization' in record:
                record['optimization'].pop('accounting', None)
        if old != new:
            raise ValueError(f'Scientific record mismatch in {item}')
        print(f'PASS {item} identical scientific results, 0 new E/g')

if __name__ == '__main__':
    verify(Path(sys.argv[1]), Path(sys.argv[2]))
