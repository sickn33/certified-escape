"""Reject false margin transfer, substituted weights and a changed premise."""
from attach import *
from replay import wire
import tempfile
def test(tag):
    name=tag+'.net'
    prefix=Path('clearance-'+tag+'.zip')
    if prefix.exists():
        with zipfile.ZipFile(prefix) as z:blob=z.read(prefix.stem+'/premise.zip')
    else:blob=Path('premise.zip').read_bytes()
    compare(blob,tag)
    def reject(f):
        try:f()
        except (AssertionError,zipfile.BadZipFile,RuntimeError,KeyError):return
        raise AssertionError('unexpected acceptance')
    reject(lambda:compare(blob,('c91' if tag!='c91' else 'c90')))
    data=bytearray(blob)
    data[len(blob)//2]^=1
    reject(lambda:compare(bytes(data),tag))
    with tempfile.TemporaryDirectory(dir='.') as tmp:
        tmp=Path(tmp)
        for fn in ['wedge.cpp','check.cpp','mp.h','neural.h','curvature.h','build.sh']:
            (tmp/fn).write_bytes(Path(fn).read_bytes())
        gain=Path('gain.h').read_text()
        assert gain.count('998)')==1
        (tmp/'gain.h').write_text(gain.replace('998)','3000)'))
        subprocess.run(['sh','build.sh','wedge'],cwd=tmp,check=True)
        invalid=tmp/'zero.net';invalid.write_text('0 '*217)
        r=subprocess.run(['./wedge',str(invalid)],input=wire(),text=True,capture_output=True)
        assert r.returncode==2 and not r.stdout
        r=subprocess.run([str(tmp/'wedge'),name],input=wire(),text=True,capture_output=True)
        assert r.returncode==3 and 'UNPROVED' in r.stderr and 'STRIP ' not in r.stdout
        print(tag,'rejected wrong member, corrupted archive, zero network and gain 0.003')
        print('The last perturbation is an inconclusive derivative bound, not a trajectory counterexample.')
if __name__=='__main__':test(sys.argv[1])
