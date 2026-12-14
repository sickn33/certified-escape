"""Negative controls on the four-dimensional verifier and the trajectory joins."""
import sys,copy,json,tempfile,os,contextlib
from pathlib import Path
from report import *
from parallel import assemble
import history
sys.path.insert(0,str(Path('path').resolve()))
import rational,independent
if not __debug__:raise RuntimeError('Assertions required')
def rejects(name,fn):
    try:fn()
    except (AssertionError,RuntimeError,ValueError,TypeError):
        print('REJECT',name,flush=True)
        return
    raise RuntimeError('accepted invalid input '+name)
def tests(tag):
    h=target()
    dst=Path('bad-roots.tmp')
    origin=Path('results/'+tag+'.roots')
    assert assemble(tag,origin)['trace'][0][0]==h
    rows=[json.loads(line) for line in origin.read_text().splitlines()]
    def probe(name,fn):
        r=copy.deepcopy(rows);fn(r)
        dst.write_text(''.join(json.dumps(q)+'\n' for q in r))
        rejects(name,lambda:assemble(tag,dst))
    probe("dropped-root",lambda r:r.pop(4))
    probe("duplicated-root",lambda r:r.__setitem__(2,r[1]))
    probe("rate-at-threshold",lambda r:r[4].__setitem__(4,'-0.00099999'))
    probe("nan",lambda r:r[7].__setitem__(6,'nan'))
    probe("digest-mismatch",lambda r:r[0]['files'].__setitem__('horizon','0'*64))
    probe("ledger-closure",lambda r:r[-1].__setitem__('finished',0))
    probe("negative-count",lambda r:r[1].__setitem__(3,'-1'))
    dst.unlink()
    net=Path(tag+'.net')
    text=net.read_text();q=text.split()
    bad=Path('wrong.net')
    for test,z in [('short',q[:-1]),('extra',q+['1']),('corrupt',q[:22]+['NaN']+q[23:]),('magnitude',q[:-1]+['1000'])]:
        bad.write_text(' '.join(z)+'\n')
        rejects(test,lambda:run(bad,'edges',extra=edges()))
    bad.write_text(' '.join(q[:-1]+['-1.0'])+'\n')
    assert run(bad,'edges',extra=edges(),expected=3)[0]=='EDGE_WITNESS'
    print('REJECT biased-graph')
    if h==10:
        assert run('t11.net','edges',extra=edges(),expected=3)[0]=='EDGE_WITNESS'
        print('REJECT full-transfer')
    rejects('wrong-slab-count',lambda:run(net,'edges',extra='255\n'+edges().split('\n',1)[1]))
    rejects('bad-range',lambda:run(net,'hjb',5,4))
    rejects('wrong-terminal-time',lambda:run(net,'terminal',24))
    p=subprocess.run(['./deadline',str(net),'hjb','0','64'],input=const(),text=True,capture_output=True,env=dict(os.environ,NODE_CAP='1'))
    assert p.returncode==3 and p.stdout.startswith('UNKNOWN')
    print('INCONCLUSIVE budget-stop')
    bad.unlink()
    row=json.load(open('past.json'))[0]
    for k,item in [(0,'0'),(1,'-0.1'),(2,'1'),(3,['0']),(4,['-1']),(5,['0.9'])]:
        a=copy.deepcopy(row);a[k]=item
        rejects('invalid-support-'+str(k),lambda:history.solve(a))
    f=json.load(open('path/results/arc%02d.json'%h));assert f['target']==h
    for name,change in [
        ('clock',lambda d:d.__setitem__('target',h+1)),
        ('duration',lambda d:d['segments'][1].__setitem__('duration','0.37')),
        ('join',lambda d:d['segments'][0]['knots'][-1].__setitem__(1,'0.0001')),
        ('initial',lambda d:d['segments'][0]['knots'][0].__setitem__(1,'1')),
        ('excess-force',lambda d:d['segments'][0]['knots'][5].__setitem__(2,'100')),
        ('exit',lambda d:d['segments'][1]['knots'][-1].__setitem__(0,'.9999'))]:
        r=copy.deepcopy(f);change(r)
        rejects(name+'-P',lambda:rational.certify(r))
        rejects(name+'-B',lambda:independent.replay(r,h))
    print('NEG4_PASS',h)
if __name__=='__main__':tests(sys.argv[1])
