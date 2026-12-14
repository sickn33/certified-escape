"""Fault injection in both proofs of the flight family and the angular section."""
from bounds import *
import family,power,tempfile
if not __debug__:raise RuntimeError('Assertions required')
def reject(label,f):
    try:f()
    except (AssertionError,ValueError,TypeError):
        print('REJECT',label)
        return
    raise RuntimeError(label+' accepted')
def run(tag):
    band=json.loads(Path('results/'+tag+'.band').read_text())
    k,A,K,top=[band[x] for x in ('transport_ppm','intercept_mm_s','loss_m_s','upper_parameter_ppm')]
    args=[str(x) for x in [k,A,K,top]]
    raw=Path('grid.in').read_bytes()
    def bad(label,name,p,*params,net=tag+'.net',content=raw):
        z=subprocess.run(['./'+name,net,str(p),*params],input=content,capture_output=True)
        assert z.returncode in (2,3,4) and not z.stdout.startswith((b'PATCH ',b'ENVELOPE ')),label
        print('REJECT',label)
    d=json.loads(Path('family.json').read_text())
    for label,idx,key,y in [('broken-launch',0,1,'-0.01'),('exit-inside',2048,0,'.99999'),
                              ('reverse-speed',2048,1,'-1'),('excess-force',1,2,'1000000'),('negative-w',1,3,'-1')]:
        v=d['refs'][1]['knots'][idx];old=v[key];v[key]=y
        reject('tensor-'+label,lambda:family.proof(d))
        reject('power-'+label,lambda:power.check(d))
        v[key]=old
    d['refs'][1]['duration']='1.8'
    reject('tensor-duration',lambda:family.proof(d))
    reject('power-duration',lambda:power.check(d))
    reject('bad-speed-loss',lambda:target(A,800,top))
    reject('missing-interval',lambda:target(A,K,4400))
    reject('mass-cap',lambda:measure(tag,251,A,K))
    reject('integer-ceiling',lambda:integer_check(tag,k,1729700,K,top))
    with tempfile.TemporaryDirectory() as loc:
        p=Path(loc)/'bad.patch';ref=tag+'.patch'
        values=Path(ref).read_text().split();assert len(values)==56
        for label,wrong in [('incomplete',values[:-1]),('illegal-side',['1',*values[1:]]),
                ('too-many',values+['1']),('negative',values[:9]+['-1']+values[10:])]:
            p.write_text(' '.join(wrong)+'\n')
            bad('contact-'+label,'contact',p)
            bad('section-'+label,'envelope',p,*args)
        p.write_text(' '.join('100000' if i>0 and 0<j<7 else '0' for i in range(7) for j in range(8))+'\n')
        bad('contact-unphysical','contact',p)
        bad('section-overclaim','envelope',ref,str(k),'1729700',str(K),str(top))
        bad('argument','envelope',ref,str(k)+'x',*args[1:])
        bad('bad-excess','envelope',ref,'251',*args[1:])
        bad('input-truncated','contact',ref,content=raw[:90])
        q=Path(loc)/'missing.net';q.write_text('0 '*217)
        bad('contact-zero','contact',ref,net=str(q))
        bad('section-zero','envelope',ref,*args,net=str(q))
    print('FRONTIER_NEGATIVE_PASS',31)
if __name__=='__main__':run(sys.argv[1])
