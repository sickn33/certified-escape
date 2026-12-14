"""The cross-section and duration claims must fail on these substitutions."""
from full_power import Q,join,spiral,json,Path
from mass_window import check,fixed,goal
from copy import deepcopy
import sys
if not __debug__:raise RuntimeError('Assertions required')
def expect(name,call,*args):
    try:call(*args)
    except AssertionError:
        print('REJECT',name)
        return
    raise RuntimeError('Accepted '+name)
def run(tag,ppm):
    assert ppm>1
    expect('thrust',spiral,Q('1.4'))
    expect('duration',spiral,Q('1.0'))
    path=json.load(open('../witness/improved.json'))
    expect('short-ramp',join,[path],Q('1.1'),Q('0.25'))
    for i,k in enumerate([0,1,3]):
        d=deepcopy(path);d['knots'][0][k]='2'
        expect('join-'+str(k),join,[d])
    assert fixed(tag,ppm-1)[0]>goal
    expect('insufficient-residual',check,tag,ppm-1)
    expect('dry',check,tag,0)
    expect('wrong-layer',fixed,tag,100001)
    print('MISSION_NEGATIVE_PASS 9')
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]))
