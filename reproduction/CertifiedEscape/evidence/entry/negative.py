"""Each malformed comparison probe or excessive proposed conclusion must be rejected."""
from copy import deepcopy
from fractions import Fraction as R
import json
from pathlib import Path
import tempfile
from check import check,griddata
if not __debug__:raise RuntimeError('Assertions required')
def reject(label,f):
    try:f()
    except AssertionError:print('REJECT',label);return
    raise RuntimeError('False acceptance '+label)
g=griddata()
for tag in ['near','far']:
    d=json.loads(Path(tag+'.json').read_text())
    def change(label,i,j,value):
        a=deepcopy(d);a['knots'][i][j]=value
        reject(tag+'-'+label,lambda:check(tag,a,g))
    change('entry',0,1,'0')
    change('wrong-face',0,0,'1')
    change('exit-speed',4096,1,'0.5')
    change('non-exit',4096,0,'.9999')
    change('radius',1,0,'1.1')
    change('force',1,2,'1000')
    change('transverse',2,3,'-.1')
    reject(tag+'-mass',lambda:check(tag,dict(d,duration='1.25'),g))
    reject(tag+'-amplitude',lambda:check(tag,d,g,R('.673' if tag=='near' else '.069')))
    reject(tag+'-short',lambda:check(tag,dict(d,knots=d['knots'][1:]),g))
with tempfile.TemporaryDirectory() as work:
    p=Path(work)/'grid'
    p.write_bytes(Path('best.json').read_bytes()+b'\n')
    reject('wrong-grid',lambda:griddata(p))
print('ENTRY_NEGATIVE_PASS',21)
