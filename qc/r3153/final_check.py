"""Verify every Advanced execution under the published wrapper on exact checkpoints."""
from replay import *
for p in sorted(raw.glob('*_ADV/timing.json')):
    with contextlib.redirect_stdout(sys.stdout):
        replay(p.parent)
