"""Sanity checks that break the trajectory, the transport proof or the file format."""
import tempfile,subprocess,copy,sys
from pathlib import Path
import lower,alternate,square
from fractions import Fraction as F
if not __debug__:raise RuntimeError('Assertions required')
def change(which,Z):
    pre=Z[22][0][1]
    out=Z[22][1][1]
    if which==0:pre[0][0]=pre[0][0]+1
    if which==1:out[-1][0]=out[-1][0]+1
    if which==2:out[0][1]=out[0][1]+1
    if which==3:pre[-1][3]=pre[-1][3]-1
    if which==4:pre[1][0]=pre[1][0]+1
    if which==5:out[1][0]=out[1][0]-1
    if which==6:out[1][2]=out[1][2]+10
    if which==7:out[1][4]=out[1][4]+10
    if which==8:
        d,y=Z[22][1]
        Z[22][1]=(d*2,y)
def must_fail(test,description):
    try:test()
    except AssertionError:print('REJECT',description,flush=True);return
    raise AssertionError('Accepted alteration '+description)
def paths():
    for obj,fn,tag in [(lower.load(),lower.audit,'tensor'),(alternate.data(),alternate.test,'power')]:
        fn(obj,20,[0])
        for k in range(9):
            z=obj.copy()
            z[22]=copy.deepcopy(obj[22])
            change(k,z)
            must_fail(lambda:fn(z,20,[0]),tag+'-'+str(k))
def transport():
    data=Path('chosen/40.coef').read_text().splitlines()
    def task(name,arg,rows,code,cap=410,contains=''):
        p=Path(d)/'40.coef';p.write_text('\n'.join(rows)+'\n')
        proc=subprocess.run(['./transport','p12.net',str(p),'40',str(cap),*arg],
                   input=Path('p12.in').read_text(),capture_output=True,text=True,timeout=40)
        assert proc.returncode==code and contains in proc.stdout,(name,proc.returncode,proc.stdout)
        if code:print('REJECT',name,flush=True)
    with tempfile.TemporaryDirectory() as d:
        task('control',['edges'],data,0)
        task('insufficient ceiling',['edges'],data,3,1,'EDGE_FAILED')
        w=square.Window(40,1,d)
        must_fail(lambda:square.prove(w.exit,2,10000),'squared exit')
        task('bad degree',['edges'],['4',*data[1:]],2)
        task('short graph',['edges'],data[:-1],2)
        task('trailing',['edges'],[*data,'0'],2)
        task('missing time interval',['hjb','0','42'],data,2)
        def altered(i,x):
            rows=[data[0]]
            for v in data[1:]:
                a=v.split();a[i]=x;rows.append(' '.join(a))
            return rows
        task('broken inlet',['edges'],altered(12,'1.2'),3,410,'EDGE_FAILED')
        w=square.Window(40,410,d)
        must_fail(lambda:square.prove(lambda *args:w.enter(0,*args),3,2000),'squared entry')
        task('oversized shift',['edges'],altered(12,'2.1'),2)
        task('bad slope',['hjb','0','1'],altered(13,'0.8'),3,410,'SHIFT_FAILED')
        w=square.Window(40,410,d)
        must_fail(lambda:square.prove(lambda *args:w.flow(0,*args),4,10000),'squared contact')
if __name__=='__main__':
    paths()
    transport()
    print('WINDOW_NEGATIVE_PASS',flush=True)
