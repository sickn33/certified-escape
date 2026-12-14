"""Verify the stored supplementary transcripts. No HJB traversal occurs here."""
from fractions import Fraction as Q
import hashlib,math,csv,json,tempfile
from pathlib import Path
import anchors
if not __debug__:raise RuntimeError('Assertions required')
HERE=Path(__file__).resolve().parent
E=HERE.parent
ROOT=E.parent
def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def one(lines,key):
    fields,=[line.split() for line in lines if line.startswith(key+' ')]
    return fields[1:]
def transcript(label,n,anchor):
    seen=set()
    for line in (HERE/(label+'.sha256')).read_text().splitlines():
        h,f=line.split('  ',1)
        p=Path(f)
        assert f not in seen and p.parts[0]=='evidence' and '..' not in p.parts
        assert h==digest(ROOT/p),f
        seen.add(f)
    assert len(seen)==n and all('evidence/alternate/'+name in seen for name in
        ('anchors.py','outward.h','test.py','test.cpp','alternate.py'))
    lines=(HERE/(label+'.log')).read_text().splitlines()
    assert one(lines,'ANCHOR_PROOF')==['160','10241']
    assert one(lines,'ALTERNATE_PRIMITIVES')==['4049','4100','46968','4']
    assert one(lines,'CPU')==['8']
    shipment,=one(lines,'INPUT_OK')
    assert lines[0]=='INPUT_OK '+shipment and len(shipment)==64
    assert shipment==bytes.fromhex(shipment).hex()
    assert not any('Traceback' in t or 'ERROR' in t or 'SMOKE' in t for t in lines)
    name={'escape':'ALTERNATE_INPUTS','clocks':'CLOCK_SOURCES','baselines':'RAW_INPUTS'}[label]
    fields=one(lines,name)
    assert fields[-2:]==[digest(HERE/'outward.h'),anchor]
    return lines,seen,fields[:-2]
def free(lines,seen,identity):
    ref=json.loads((E/'masslift/results/c22.json').read_text())
    assert identity==[digest(E/'masslift/dual-c22.cpp'),ref['sha256']]
    a,b,c,d=map(int,one(lines,'SPAN_EXACT'))
    assert Q(a,b)==Q(float('.1'))>Q(1,10) and Q(c,d)==Q(a,b)/8>Q(1,80)
    assert {'evidence/strict/results/capture-c22.json','evidence/replay/parallel_trees.py',
            'evidence/masslift/dual-c22.cpp','evidence/masslift/c22.net'}<=seen
    waves=[list(map(int,t.split()[1:])) for t in lines if t.startswith('WAVE ')]
    count,changed=0,0
    for i,(k,n,open_nodes) in enumerate(waves):
        assert n>count and n+open_nodes>=1440 and (n+open_nodes)%2==0
        if i+1<len(waves):assert k==1+i*5 and open_nodes>0
        else:assert open_nodes==0 and (k==1 or 1+(i-1)*5<k<=1+i*5)
        count=n
    roots,n,dom,changed=map(int,one(lines,'ALTERNATE_DIFFERENTIAL'))
    assert roots==1440 and n==count and 0<=dom<=(n+roots)//2 and 0<=changed<=roots
    # These are assertions on the archived run, not conditions for the
    # adaptive traversal, which may have other sizes on other platforms.
    old=json.loads((E/'strict/results/capture-c22.json').read_text())
    assert old['tag']=='c22' and old['inputs']['c22.net']==identity[1]
    assert [(a,b) for a,b,_,_ in old['trees']]==[(i,m) for i in range(360) for m in range(4)]
    assert changed==0 and sum(t[2] for t in old['trees'])==n and sum(t[3] for t in old['trees'])==dom
    assert Q(one(lines,'ALTERNATE_SECONDS')[0])>0
    k,extra,angle,rate=one(lines,'ALTERNATE_SHIFT')
    assert int(k)==ref['offset_ppm'] and Q(rate)<0
    assert int(extra)>=720 and int(angle)>=360 and int(extra)%2==int(angle)%2==0
    assert int(extra)==ref['transport']['nodes']
    assert int(angle)==ref['contact']['nodes']+56
    for section in ('exit','wet'):
        lo,hi,mm=map(int,one(lines,'ALTERNATE_TRACE '+section)[1:])
        a,b=ref[section]['nm_s']
        assert 0<lo<hi and (a,b)==(lo,hi)
        assert (hi+999999)//1000000==mm==ref[section]['mm_s']
        if section=='wet':assert hi<ref['target_nm_s']
    total=n+int(extra)+int(angle)
    expected=['c22',str(roots),str(n),str(total-n),str(total),str(ref['exit']['mm_s'])]
    assert lines[-1].split()==['ALTERNATE_PASS',*expected] and one(lines,'ALTERNATE_PASS')==expected
    return n,total,changed
def clock(lines,seen,identity):
    assert identity==[digest(E/'four/deadline.cpp')]
    assert {'evidence/alternate/clocks.py','evidence/four/deadline.cpp','evidence/four/results/cases.csv'}<=seen
    records={r['case']:r for r in csv.DictReader((ROOT/'results/timed.csv').read_text().splitlines())}
    total=0
    for t in ('p05','p08','p10','p12'):
        r=records[t]
        case,roots,cnt,rate,edges,term,orig,shifted,net=one(lines,'ALTERNATE_CLOCK '+t)
        assert case==t and int(roots)==64 and int(cnt)>=64 and int(cnt)%2==0
        assert Q(rate)<Q(-1,1000) and int(edges)>=256 and int(term)>=8
        assert net==r['sha256']==digest(E/'four/localized'/(t+'.net'))
        assert r['upper_mm_s']==orig and r['shifted_mm_s']==shifted
        assert (cnt,edges,term)==(r['hjb_boxes'],r['inlet_boxes'],r['terminal_boxes'])
        assert one(lines,'CLOCK_ALLOWANCE '+t)==[t,r['linear_1e6'],r['quadratic_1e6'],shifted,r['shifted_arb_nodes'],'True']
        total+=int(cnt)
    k,m,sec=one(lines,'ALTERNATE_CLOCK_PASS')
    assert lines[-1].split()==['ALTERNATE_CLOCK_PASS','4','256',sec] and Q(sec)>0
    return total
def unrestricted(lines,seen,identity):
    assert identity==[digest(E/'plain8/best.json'),digest(E/'masslift/grid.in')]
    assert {'evidence/alternate/baselines.py','evidence/plain12/width12.zip',
            'evidence/plain8/r0.net','evidence/plain8/a30.net'}<=seen
    import zipfile
    with zipfile.ZipFile(E/'plain12/width12.zip') as archive:
        b,=[x for x in csv.DictReader(archive.read('width12/certified.csv').decode().splitlines()) if x['id']=='b08']
    old={x['checkpoint']:x for x in csv.DictReader((E/'plain8/curve.csv').read_text().splitlines())}
    curve={x['checkpoint'].lower():x for x in csv.DictReader((ROOT/'results/curve.csv').read_text().splitlines())}
    total=0
    for t in ('r0','a30','b08'):
        case,cells,roots,n,lo,hi,mm,net,elapsed=one(lines,'ALTERNATE_RAW '+t)
        cells,roots,n,lo,hi,mm=map(int,(cells,roots,n,lo,hi,mm))
        assert case==t and cells==360 and roots==(1080 if t=='r0' else 1440)
        assert n>=roots and n%2==0 and 0<Q(elapsed)
        assert net==curve[t]['network_sha256'] and n==int(curve[t]['primary_hjb_nodes'])
        assert mm==Q(curve[t]['raw_m_s'])*1000 and (hi+999999)//1000000==mm
        a,bound=((int(b['trace_lo_nm_s']),int(b['trace_hi_nm_s'])) if t=='b08' else
                 (int(old[t]['trace_lower_nm_s']),int(old[t]['trace_upper_nm_s'])))
        assert 0<lo<hi and (lo,hi)==(a,bound)
        total+=n
    assert lines[-1]=='ALTERNATE_RAW_PASS 3 1080 3960'
    return total

def rejects(fn,args,substitutions):
    for before,after in substitutions:
        lines,seen,identity=args
        test=[s.replace(before,after,1) if s.startswith(before) else s for s in lines]
        assert test!=lines
        try:fn(test,seen,identity)
        except (ValueError,AssertionError):continue
        raise AssertionError('Modified supplementary transcript accepted')
def main():
    with tempfile.TemporaryDirectory() as w:
        p=Path(w)/'table.h'
        anchors.build(p)
        anchor=digest(p)
    raw=transcript('escape',23,anchor)
    time=transcript('clocks',291,anchor)
    baseline=transcript('baselines',18,anchor)
    n,total,changed=free(*raw)
    c=clock(*time)
    base=unrestricted(*baseline)
    rejects(free,raw,[('WAVE 1 ','WAVE 4 '),('ALTERNATE_DIFFERENTIAL 1440 ','ALTERNATE_DIFFERENTIAL 1439 '),
                      ('ALTERNATE_TRACE exit ','REMOVED '),('ALTERNATE_SHIFT 249 ','ALTERNATE_SHIFT 250 '),
                      ('ALTERNATE_PASS c22 ','ALTERNATE_PASS other ')])
    rejects(clock,time,[(f'ALTERNATE_CLOCK {t} 64 ',f'ALTERNATE_CLOCK {t} 63 ') for t in ('p05','p08','p10','p12')])
    rejects(unrestricted,baseline,[(f'ALTERNATE_RAW {t} 360 ',f'ALTERNATE_RAW {t} 359 ') for t in ('r0','a30','b08')])
    rejects(free,raw,[('ALTERNATE_DIFFERENTIAL 1440 8180524 589263 0','ALTERNATE_DIFFERENTIAL 1440 8180524 589263 1'),
                      ('ALTERNATE_SHIFT 249 183758 1128','ALTERNATE_SHIFT 249 183758 1126'),
                      ('ALTERNATE_TRACE wet 1729774839754','ALTERNATE_TRACE wet 1729774839753'),
                      ('ALTERNATE_SECONDS ','ALTERNATE_SECONDS -')])
    rejects(clock,time,[(f'ALTERNATE_CLOCK {t} 64 ',f'ALTERNATE_CLOCK {t} 64 1') for t in ('p05','p08','p10','p12')])
    rejects(unrestricted,baseline,[(f'ALTERNATE_RAW {t} 360 {roots} ',f'ALTERNATE_RAW {t} 360 {roots} 2') for t,roots in [('r0',1080),('a30',1440),('b08',1440)]])
    print('ALTERNATE_RECORD_PASS',n,total,changed,c,base,23)
if __name__=='__main__':main()
