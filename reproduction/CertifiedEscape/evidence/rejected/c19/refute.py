"""A confirmed strict-margin failure is not a failure of sign alone."""
from fractions import Fraction as Q
import hashlib,sys,subprocess
from pathlib import Path
from cert import wire,invoke
from guardproof import verify
if not __debug__:raise RuntimeError('Assertions required')
for c in ('shape','dual'):
    subprocess.run(['sh','build.sh',c],check=True)
verify()
for tag in sys.argv[1:]:
    assert Path('grid.in').read_text().split()==wire().split()
    output=invoke(['./dual','0','18',tag+'.net','1',tag+'.counter'],3)
    assert output==(Path('results')/(tag+'.margin')).read_text().strip()
    hits=[l.split() for l in output.splitlines() if l.startswith('WITNESS ')]
    assert len(hits)>0 and all(Q(-1,1000)<Q(row[-2])<=Q(row[-1]) for row in hits)
    print('MARGIN_REJECTED',tag,hashlib.sha256(Path(tag+'.net').read_bytes()).hexdigest(),len(hits),hits[0][-2],hits[0][-1])
