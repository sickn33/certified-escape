from cert import *
import tempfile
with tempfile.TemporaryDirectory(dir='.') as tmp:
    path=Path(tmp)/'bad.net'
    for s in ('0 '*112,'0 '*113+' 1','nan '+'0 '*112):
        path.write_text(s)
        p=subprocess.run(['./check','0','18',str(path),'1'],input=wire(),text=True,capture_output=True)
        assert p.returncode!=0 and 'TOTAL' not in p.stdout
for name in ['r0']+[r['checkpoint'] for r in csv.DictReader(open('curve.csv')) if not r['upper_mm_s']]:
    p=invoke(['./check','0','18',name+'.net','1',name+'.pts'],3)
    assert p.startswith('WITNESS ') and float(p.splitlines()[0].split()[-2])>-.001
    if name in ('a5','a27'):assert float(p.splitlines()[0].split()[-2])>0
    print(name,p.splitlines()[0])
assert subprocess.run(['./check','0','0','r1.net','1'],input=wire(),text=True).returncode==2
print('PASS: incomplete or extra parameters, NaN, strict margin, empty range')
for name in ('a3','a5','a27'):
    out=invoke(['./jet','0','18',name+'.net','1',name+'.pts'],3)
    assert out.startswith('WITNESS ') and float(out.splitlines()[0].split()[-2])>-.001
print('PASS: shared point checks on both builds')
