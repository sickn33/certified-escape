"""Independent negative controls. Each tested mutation must be rejected."""
from pathlib import Path
import tempfile,sys,json,os
from contextlib import redirect_stdout
from io import StringIO
import radial,orthogonal,ordinate,substitute,amplitude
if not __debug__:raise RuntimeError('Assertions required')
def expect(name,call,*args):
    try:
        with redirect_stdout(StringIO()):call(*args)
    except AssertionError:
        print('REJECT',name)
        return
    raise RuntimeError('Accepted '+name)
def check(path,curved=False):
    ref=json.load(open('improved.json'))
    curve=json.load(open('curved.json' if curved else 'compact.json'))
    branch=curve['stages'][0]
    changes=[
      ('join',branch['high']['knots'][-1],1,'0'),
      ('radial',branch['high']['knots'][9],2,'100'),
      ('physical',curve['launch']['knots'][12],4,'100'),
      ('direction',branch['scales'][0],2,'0.5'),
      ('slope',branch['scales'][3],1,'2'),
      ('index',branch,'k',2841)]
    for name,row,index,val in changes:
        orig=row[index]
        assert orig!=val
        row[index]=val
        expect('bernstein-'+name,orthogonal.verify,ref,curve,curved)
        expect('radial-'+name,radial.audit,ref,curve,curved)
        row[index]=orig
    pwd=Path.cwd()
    g=Path('best.json').read_bytes()
    net=Path(path).read_text().split();assert len(net)==217
    with tempfile.TemporaryDirectory() as name:
        try:
            os.chdir(name)
            Path('best.json').write_bytes(g+b' ')
            expect('grid-tensor',ordinate.check)
            expect('grid-substitution',substitute.check)
            Path('best.json').write_bytes(g)
            net[-1]='0.5'
            Path('candidate.net').write_text(' '.join(net))
            expect('readout',amplitude.layer,'candidate.net')
        finally:os.chdir(pwd)
    print('CURVED_NEGATIVE_PASS' if curved else 'COMPACT_NEGATIVE_PASS',2*len(changes)+3)
if __name__=='__main__':check(sys.argv[1],sys.argv[2:]==['curved'])
