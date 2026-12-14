"""Mutations of the comparison path and margin must fail."""
from check import *
import copy
data=json.loads(Path('strict.json').read_text())
def reject(name,modify,eps=eta):
    d=copy.deepcopy(data);modify(d)
    try:check(d,eps)
    except AssertionError as e:
        print('REJECT',name,str(e)[:88])
        return
    raise RuntimeError('accepted '+name)
for tag,i,k,value in [('start',0,1,'-0.1'),('initial-speed',0,3,'0.5'),('exit',-1,0,'0.99999'),
                      ('acceleration',1,2,'234'),('reverse',2,3,'-0.1'),('terminal',-1,1,'0')]:
    reject(tag,lambda d:d['knots'][i].__setitem__(k,value))
reject('changed-step',lambda d:d.__setitem__('duration','1.14'))
reject('short',lambda d:d['knots'].pop(1))
reject('above-margin',lambda d:None,R(11,10000))
reject('insufficient-margin',lambda d:None,R(1,1000000))
print('RATE_NEGATIVE_PASS',10)
