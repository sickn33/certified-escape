"""Read the actual PDF with Poppler and reconcile the reported intervals with the proof data."""
import csv,json,re,subprocess,sys
from pathlib import Path
from fractions import Fraction as Q
if not __debug__:raise RuntimeError('Assertions required')
ROOT=Path(__file__).resolve().parent
R=ROOT/'results'
def items(name):
    with open(R/(name+'.csv'),encoding='utf-8',newline='') as f:return list(csv.DictReader(f))
def load(name):return json.loads((R/(name+'.json')).read_text())
def units(num,places=3):
    assert isinstance(num,int) and num>=0
    base=10**places
    return f'{num//base}.{num%base:0{places}d}'
def bare(txt):return ''.join(txt.split())
def test(text):
    pages=[p for p in text.split('\f') if p.strip()]
    assert len(pages)==14 and '??' not in text
    assert len(re.findall(r'(?m)^\s*\[\d+\]\s+',pages[-1]))==19
    assert 'Table 1.' in pages[7] and 'Table 2.' in pages[11] and 'Table 3.' in pages[11]
    assert 'Figure 1.' in pages[7] and 'Figure 2.' in pages[8]
    flight=load('flight')
    lo=flight['exit_floor_nm_s']//1000
    assert lo==flight['lower_um_s']
    main={row['id']:row for row in items('case319-curve')}
    byid={row['checkpoint'].lower():row for row in items('curve')}
    assert main.keys()==byid.keys()
    front=load('offset')
    k=min(front,key=lambda t:front[t]['exit']['nm_s'][1])
    val=front[k]; hi=(val['exit']['nm_s'][1]+999999)//1000000
    gap=hi*1000-lo
    rawkey=min((t for t in main if main[t]['ceiling_mm_s']),key=lambda t:int(main[t]['ceiling_mm_s']))
    strict=int(main[rawkey]['ceiling_mm_s'])
    assert hi==val['exit']['mm_s'] and gap==val['gap_um_s']
    assert val['sha256']==main[k]['network_sha256']
    assert 0<gap<10**6 and hi<1730770 and hi<strict<int(main['r0']['ceiling_mm_s'])
    parts=[int(main[k]['hjb_boxes']),val['transport']['nodes'],val['contact']['nodes']]
    assert int(byid[k]['nodes_for_offset'])==sum(parts)
    assert Q(byid[k]['running_gap_m_s'])==Q(gap,10**6)
    polynomials=R.parent/'evidence/cascade/results'
    f={words[1]:int(words[4]) for words in map(str.split,(polynomials/'flow.log').read_text().splitlines()) if words[0]=='CASCADE_PASS'}
    s={words[1]:int(words[3]) for words in map(str.split,(polynomials/'other-flow.log').read_text().splitlines()) if words[0]=='ALT_CASCADE_PASS'}
    assert f==s and f['weak']>hi*10**6 and f['strict']>strict*10**6
    for v in f.values():
        u=units(v//1000,6)
        assert u in pages[0] and u in pages[8]
    for v in (units(lo,6),units(hi),units(gap,6),units(strict)):
        assert v in pages[0] and v in pages[7],v
    def tab1(tag,count,ceiling):
        row=[r for r in pages[7].split("Figure 1.")[-1].split("Table 1.")[0].splitlines() if r.split()[:1]==[tag.upper()]]
        assert len(row)==1 and bare(row[0]).endswith(str(count)+units(ceiling)+units(ceiling*1000-lo,6)),(tag,row)
    for tag in {'r0','a30','b08','c08',rawkey,k}:
        tab1(tag,int(main[tag]['hjb_boxes']),int(main[tag]['ceiling_mm_s']))
    local=load('tent')[k]
    tab1(k+'+',parts[0]+local['contact']['nodes'],local['strict']['mm_s'])
    tab1(k+'++',sum(parts),hi)
    assert units(val['lower_microdays'],6) in pages[7] and units(val['upper_microdays'],6) in pages[7]
    band=min(load('bands').values(),key=lambda q:q['upper_width_nm_s'])
    width=units((band['upper_width_nm_s']+999999)//10**6)
    assert width in pages[0] and width in pages[7] and str(band['loss_m_s']) in pages[7]
    limits=items('continuum')
    assert len(limits)==28 and all(int(r['first_1_400'])==20+i and int(r['last_1_400'])==21+i for i,r in enumerate(limits))
    window=units(max(int(r['cap_mm_s']) for r in limits))
    assert window in pages[0] and window in pages[11]
    time_rows=items('timed')
    gap4=[];excess=[]
    for h in (5,8,10,12):
        comparisons=[r for r in time_rows if int(r['T_hundredths'])==h]
        ex=min(comparisons,key=lambda r:int(r['shifted_mm_s'] or '999999999'))
        lower=int(ex['witness_um_s']); upper=int(ex['shifted_mm_s'])
        gap_t=upper*1000-lower
        assert gap_t==int(ex['shifted_gap_um_s']) and gap_t>0
        gap4.append(gap_t)
        key=units(h,2)
        line=bare(' '.join([key,units(lower,6),units(int(ex['upper_mm_s'])),units(upper),units(gap_t,6),
                            ex['hjb_boxes'],ex['inlet_boxes'],ex['terminal_boxes']]))
        assert line in [bare(t) for t in pages[11].splitlines()],line
        aff,=[r for r in comparisons if r['case'].startswith('af')]
        flo=int(ex['affine_floor_mm_s'])
        l0,l1=map(int,(ex['floor0_nm_s'],ex['floor1_nm_s']))
        assert lower*1000<l0<upper*10**6<l1<int(ex['upper_mm_s'])*10**6
        eps=(int(ex['upper_mm_s'])*10**6-l1+999)//1000
        assert eps==(int(ex['delta1_nm_s'])+999)//1000
        excess.append(eps)
        compare=''.join([key,units(int(ex['scalar_mm_s'])),units(flo),units(int(aff['upper_mm_s'])),
                         units(l0//1000,6),units(l1//1000,6),units(eps,6)])
        assert compare in [bare(t) for t in pages[11].splitlines()],compare
    assert units(max(gap4),6) in pages[0] and units(max(excess),6) in pages[11]
    base=int(main['r0']['ceiling_mm_s'])
    assert units(base) in pages[0] and units(base-int(main['b08']['ceiling_mm_s'])) in pages[0]
    assert int(main['b10']['ceiling_mm_s'])==1734106
    assert units(base-1733792) in pages[0] and units(1733792) in pages[7]
    assert units(val['wet']['nm_s'][1],9) in pages[7]
    assert units(2028*val['excess_ppm'],6) in pages[7]
    assert '1484800' in bare(pages[7]).replace(',','')
    assert k.upper() in pages[7]
    roots=load('nodes')[k]
    count=roots['nodes']
    assert roots['roots']==1440 and count==parts[0] and (count+1440)%2==0
    leaf=(count+1440)//2
    assert 0<roots['implied']<leaf
    proof=bare(pages[12]).replace(',','')
    fragments=['Run'+k.upper()+'has1440roots',str(count)+'nodesand'+str(leaf)+'leaves',
               str(roots['implied'])+'useanalyticexclusion','checks1441pointwiserates']
    assert all(f in proof for f in fragments)
    return k,hi,lo,gap,sum(parts),gap4
def main():
    text=subprocess.check_output(['pdftotext','-layout',ROOT/'paper.pdf','-']).decode('utf-8')
    data=test(text)
    cases=(units(data[1]),units(data[2],6),units(data[3],6),units(max(data[5]),6),'1729.888986','1730.122527','0.043713','832.313','1023.755741','1735.461','1.665','1.669')
    for s in cases:
        assert s in text
        try:test(text.replace(s,'0.000000'))
        except AssertionError:continue
        raise RuntimeError('Corrupted number accepted '+s)
    print('REPORT_PASS 14 pages 19 references 3 tables',len(cases),'negative controls',*data)
if __name__=='__main__':main()
