"""Convert checked integer ledgers into manuscript tables. This is typesetting, not certification."""
from pathlib import Path
import csv,json
if not __debug__:raise RuntimeError('Assertions required')
P=Path('results')
def read(n):return list(csv.DictReader(open(P/n)))
def obj(n):return json.loads((P/n).read_text())
def decimal(n,digits):
    a=10**digits
    return '%d.%0*d'%(int(n)//a,digits,int(n)%a)
def count(n):return format(int(n),',').replace(',',r'\,')
def table(data):return ''.join(' & '.join(row)+r' \\'+'\n' for row in data)
def tables():
    l=obj('flight.json')['lower_um_s']
    assert l==1729775385 and obj('fixed.json')['trace_floor_nm_s']==1731086650825
    main=read('case319-curve.csv')
    a={r['id']:r for r in main}
    q=read('clearance-curve.csv')
    assert len(set(r['id'] for r in q))==len(q)
    assert a['r0']['ceiling_mm_s']=='1735461'
    assert a['b08']['ceiling_mm_s']=='1733796' and a['a30']['ceiling_mm_s']=='1733826'
    assert a['r1']['ceiling_mm_s']=='1736554'
    assert len(a)==len(main)
    best=10**10
    for r in main:
        if r['ceiling_mm_s']:
            cap=int(r['ceiling_mm_s'])
            best=min(best,cap)
            assert int(r['gap_um_s'])==cap*1000-l and int(r['hjb_boxes'])>0
        else:assert not r['gap_um_s'] and not r['hjb_boxes']
        assert best==int(r['best_mm_s'])
    for row in q:
        raw=a[row['id']]
        assert row['strict_boxes']==raw['hjb_boxes'] and row['strict_ceiling_mm_s']==raw['ceiling_mm_s']
        assert row['sha256']==raw['network_sha256']
        assert int(row['total_differential_boxes'])==int(row['strict_boxes'])+int(row['strip_boxes'])
        assert int(row['terminal_boxes'])==1920 and int(row['gap_um_s'])==int(row['ceiling_mm_s'])*1000-l
        assert int(row['trace_hi_nm_s'])<int(row['ceiling_mm_s'])*10**6
    tents=obj('tent.json')
    for key,u in tents.items():
        assert a[key]['network_sha256']==u['sha256']
        assert u['contact']['rate_max']<-.001 and u['contact']['roots']==360
        assert u['shifted']['mm_s']*1000-l==u['gap_um_s']
        assert u['shifted']['mm_s']<=u['strict']['mm_s']<=int(a[key]['ceiling_mm_s'])
    offsets=obj('offset.json')
    for key,u in offsets.items():
        assert tents[key]['sha256']==u['sha256']==a[key]['network_sha256']
        assert u['contact']['rate_max']<0 and u['contact']['roots']==360
        assert u['transport']['roots']==720 and 0<u['offset_ppm']<=250
        assert u['exit']['mm_s']*1000-l==u['gap_um_s']
        assert u['exit']['mm_s']<=tents[key]['shifted']['mm_s']
    local=min(offsets.values(),key=lambda d:d['gap_um_s']);tag=local['tag']
    top,=[r for r in q if r['id']==tag]
    assert local['exit']['mm_s']<=min(int(r['ceiling_mm_s']) for r in q)
    strict=min(q,key=lambda r:int(r['strict_ceiling_mm_s']))
    assert int(strict['strict_ceiling_mm_s'])==best and int(top['gap_um_s'])<10**6
    n=obj('nodes.json')[tag]
    assert n['nodes']==int(top['strict_boxes']) and n['roots']==1440
    macros=dict(BestID=tag.upper(),BestV=decimal(local['exit']['mm_s'],3),StrictV=decimal(best,3),
                StrictGap=decimal(best*1000-l,6),GapV=decimal(local['gap_um_s'],6),
                StrictNodes=count(n['nodes']),LeafNodes=count((n['nodes']+n['roots'])//2),
                Implied=count(n['implied']),StripNodes=count(top['strip_boxes']))
    macros.update(ShiftV=decimal(top['ceiling_mm_s'],3),TentV=decimal(tents[tag]['strict']['mm_s'],3),
        TentNodes=count(local['contact']['nodes']))
    macros.update(OffsetPPM=local['offset_ppm'],OffsetNodes=count(local['transport']['nodes']))
    dates=obj('offset.json')
    m=max(dates.values(),key=lambda d:d['lower_microdays'])
    assert m['wet']['nm_s'][1]<m['target_nm_s']==l*1000
    assert a[m['tag']]['network_sha256']==m['sha256']
    macros.update(TimeOffset=m['offset_ppm'],StrictID=strict['id'].upper(),MissionID=m['tag'].upper(),
        FlightDays=decimal(m['lower_microdays'],6),FullDays=decimal(m['upper_microdays'],6),
        DeadlinePPM=m['excess_ppm'],DeadlineExcess=decimal(m['spare_ug']//1000,6),
        TimeSeconds=count(m['width_seconds_upper']),TimeCeiling=decimal(m['wet']['nm_s'][1],9))
    bands=obj('bands.json')
    for key,b in bands.items():
        assert b['sha256']==offsets[key]['sha256'] and b['transport_ppm']==offsets[key]['offset_ppm']
        assert b['upper_parameter_ppm']==4451 and b['upper_width_nm_s']<500000000
    band=min(bands.values(),key=lambda d:d['upper_width_nm_s'])
    day,lo,hi=band['milestones_days_um_s'][0];assert day==300
    macros.update(BandID=band['tag'].upper(),BandA=decimal(band['intercept_mm_s'],3),BandK=band['loss_m_s'],
        BandWidth=decimal((band['upper_width_nm_s']+999999)//1000000,3),
        ThreeLower=decimal(lo//1000,3),ThreeUpper=decimal((hi+999)//1000,3))
    data=[]
    for i,desc in [('r0','Fixed grid'),('a30',r'Grid + $8\times8$'),('b08',r'Grid + $12\times12$'),('c08','Composite'),(tag,'Composite')]:
        r=a[i];data.append([i.upper(),desc,count(r['hjb_boxes']),decimal(r['ceiling_mm_s'],3),decimal(r['gap_um_s'],6)])
    if strict['id']!=tag:
        r=a[strict['id']]
        data.append([strict['id'].upper(),'Composite',count(r['hjb_boxes']),decimal(best,3),decimal(r['gap_um_s'],6)])
    data.append([tag.upper()+r'$^+$','Angular correction',count(int(top['strict_boxes'])+tents[tag]['contact']['nodes']),decimal(tents[tag]['strict']['mm_s'],3),decimal(tents[tag]['strict']['mm_s']*1000-l,6)])
    total=int(top['strict_boxes'])+local['contact']['nodes']+local['transport']['nodes']
    data.append([tag.upper()+r'$^{++}$','Mass translation',count(total),decimal(local['exit']['mm_s'],3),decimal(local['gap_um_s'],6)])
    (P/'mainrows.tex').write_text(table(data))
    tt=read('timed.csv');trows=[];brows=[];bycase={};level0=[];level1=[]
    for h in (5,8,10,12):
        rr=[r for r in tt if int(r['T_hundredths'])==h]
        assert len({(r['scalar_mm_s'],r['witness_um_s']) for r in rr})==1
        aff,=[r for r in rr if r['case'].startswith('af')]
        r=min(rr,key=lambda r:int(r['upper_mm_s']))
        assert rr[-1]==r and int(r['gap_um_s'])==int(r['upper_mm_s'])*1000-int(r['witness_um_s'])<10**6
        assert float(r['rate_upper'])<-.001 and float(r['inlet_margin'])>0
        floor,={int(v['affine_floor_mm_s']) for v in rr}
        assert int(aff['upper_mm_s'])>floor>int(r['upper_mm_s'])+15000
        tagtime=r['case'];assert tagtime=='p%02d'%h
        start=int(r['witness_um_s'])
        mm,shift=map(int,(r['upper_mm_s'],r['shifted_mm_s']))
        low0,low1=map(int,(r['floor0_nm_s'],r['floor1_nm_s']))
        assert start*1000<low0<shift*10**6<low1<mm*10**6
        assert int(r['shifted_gap_um_s'])==shift*1000-start
        assert int(r['delta0_nm_s'])==shift*10**6-low0
        assert int(r['delta1_nm_s'])==mm*10**6-low1
        assert r['arb_within_mm']==r['shifted_within_mm']=='True'
        assert r['linear_1e6'] and r['quadratic_1e6']
        level0.append(shift*1000-start)
        level1.append((mm*10**6-low1+999)//1000)
        trows.append([decimal(h,2),decimal(start,6),decimal(mm,3),decimal(shift,3),decimal(level0[-1],6),count(r['hjb_boxes']),count(r['inlet_boxes']),count(r['terminal_boxes'])])
        brows.append([decimal(h,2),decimal(r['scalar_mm_s'],3),decimal(floor,3),decimal(aff['upper_mm_s'],3),decimal(low0//1000,6),decimal(low1//1000,6),decimal(level1[-1],6)])
        bycase[h]=tagtime
    assert max(level0)<57000 and max(level1)<44000
    macros['MaxTimedGap']=decimal(max(level0),6)
    macros['MinTimedGap']=decimal(min(level0),6)
    macros['MaxTimedCost']=decimal(max(level1),6)
    (P/'timerows.tex').write_text(table(trows))
    (P/'costrows.tex').write_text(table(brows))
    (Path('values.tex')).write_text(''.join(r'\newcommand{\%s}{%s}'%(k,v)+'\n' for k,v in macros.items()))
    print('MANUSCRIPT_TABLES',macros)
if __name__=='__main__':tables()
