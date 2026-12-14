"""The contact checker must fail closed on missing boxes and an inadmissible mass lift."""
from proof import *
import tempfile
if not __debug__:raise RuntimeError('Assertions required')
tag=sys.argv[1]
record=json.loads(Path('results/'+tag+'.json').read_text())
k=record['offset_ppm']
s=Path('results/'+tag+'.'+str(k)).read_text().split()
a=Path('results/'+tag+'.cells').read_text().splitlines()
def reject(label,f):
    try:f()
    except AssertionError:print('REJECT',label);return
    raise RuntimeError('negative control passed '+label)
def bad(name,value):
    p=subprocess.run(['./'+name,*value],input=Path('grid.in').read_bytes(),capture_output=True)
    assert p.returncode!=0 and not p.stdout.startswith((b'LIFT ',b'SHIFT_TENT '))
for u in ['251','0','-1','1x']:
    bad('lift',['0','18',tag+'.net',u]);print('REJECT','lift',u)
    bad('shift_tent',[tag+'.net',u]);print('REJECT','tent',u)
reject('omission',lambda:tally(s,a[:-1],k))
reject('duplicate',lambda:tally(s,a[:-1]+a[:1],k))
reject('token',lambda:tally(s,a,k-1))
reject('wrong-count',lambda:tally(s[:3]+[str(int(s[3])+2)]+s[4:],a,k))
reject('parity',lambda:tally(s,['0 0 1 0']+a[1:],k))
reject('flag',lambda:tally(s,['0 0 2 1']+a[1:],k))
reject('missing-leaves',lambda:tally(s[:6]+[str(int(s[3])),s[-1]],a,k))
reject('unsafe-transport',lambda:identities(251))
with tempfile.TemporaryDirectory() as loc:
    q=Path(loc)/'dummy.net'
    q.write_text('0 '*217)
    bad('lift',['0','18',str(q),str(k)]);print('REJECT zero')
    bad('shift_tent',[str(q),str(k)]);print('REJECT zero-correction')
print('LIFT_NEGATIVE_PASS',18)
