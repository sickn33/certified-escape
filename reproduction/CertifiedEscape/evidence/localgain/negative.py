"""Mutations of the local verification problems and their domain checks."""
from proof import Path,contact,Section,fixed,check,target,sys
import subprocess
if not __debug__:raise RuntimeError('Assertions required')
def rejects(name,fn,*args):
    try:fn(*args)
    except (AssertionError,subprocess.CalledProcessError):
        print('REJECT',name);return
    raise RuntimeError('Accepted '+name)
def call(binary,source,*args):
    return subprocess.run(['./'+binary,*args],input=source,capture_output=True,check=True)
def negative(tag,ppm):
    wire=Path('grid.in').read_bytes()
    net=tag+'.net'
    rejects('wrong margin',call,'tent',wire,net,'2')
    rejects('truncated grid',call,'tent',wire[:512],net,'1')
    rejects('count',call,'tent',wire.replace(b'18 20 ',b'17 20 ',1),net,'1')
    rejects('span',call,'tent',wire.replace(b'0.1 ',b'0.09 ',1),net,'1')
    rejects('invalid sign',call,'section',wire,net,'1','0','2')
    rejects('wet slice above cap',call,'section',wire,net,'1','5001','0')
    rejects('negative mass',call,'section',wire,net,'1','-1','0')
    rejects('wet integer above cap',Section,Path('.'),tag,5001)
    assert ppm>1 and fixed(tag,ppm-1)[0]>target
    rejects('insufficient residual',check,tag,ppm-1)
    ln=Path(net).read_text().split()
    try:
        # A steep negative radial slope makes the coast rate fail.
        new=[0.0]*217
        new[0]=1;new[36]=-0.9;new[48]=1;new[204]=-75
        for key,data in [('zero',[0]*217),('steep',new),('trailing',ln+[1])]:
            path=Path('.negative.net')
            path.write_text(' '.join(map(str,data))+'\n')
            rejects(key,call,'tent',wire,str(path),'1')
    finally:path.unlink(missing_ok=True)
    print('TENT_NEGATIVE_PASS 12')
if __name__=='__main__':negative(sys.argv[1],int(sys.argv[2]))

