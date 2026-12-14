"""Produce a single chronological CSV from the three independently checked ledgers."""
from tables import obj,read,P,decimal,csv
def combine(path):
    raw=read('case319-curve.csv')
    clearance={r['id']:r for r in read('clearance-curve.csv')}
    local=obj('tent.json')
    lifts=obj('offset.json')
    lower=obj('flight.json')['lower_um_s']
    columns='checkpoint source decision raw_m_s raw_margin_0p001 shifted_shell_m_s local_strict_exact_radius_m_s local_shifted_exact_radius_m_s best_this_step_m_s gap_this_step_m_s running_best_m_s running_gap_m_s primary_hjb_nodes shift_nodes local_nodes prior_rate_nodes offset_ppm offset_exact_radius_m_s offset_transport_nodes offset_angle_nodes nodes_for_offset normalized_direct_m_s network_sha256'.split()
    output=[];record=None
    def fmt(x):return decimal(x,3) if x is not None else ''
    def gap(x):return decimal(1000*x-lower,6) if x is not None else ''
    for r in raw:
        tag=r['id'];base=int(r['ceiling_mm_s']) if r['ceiling_mm_s'] else None
        a=clearance.get(tag);b=local.get(tag)
        displaced=first=second=None
        h=int(r['hjb_boxes']) if base is not None else ''
        extra=tent=''
        if a:
            assert int(a['strict_ceiling_mm_s'])==base and a['sha256']==r['network_sha256']
            displaced=int(a['ceiling_mm_s']);extra=int(a['strip_boxes'])
        if b:
            assert a and b['sha256']==r['network_sha256']
            first=b['strict']['mm_s'];second=b['shifted']['mm_s'];tent=b['contact']['nodes']
        ppm=more=angle=total=''
        new=None
        if tag in lifts:
            lv=lifts[tag]
            assert b and lv['sha256']==r['network_sha256']
            ppm=lv['offset_ppm'];new=lv['exit']['mm_s']
            more=lv['transport']['nodes'];angle=lv['contact']['nodes']
            total=h+more+angle
        direct=1733792 if tag=="b10" else 1733796 if tag=="b08" else None
        ok=[x for x in (base,displaced,first,second,new,direct) if x is not None]
        step=min(ok) if ok else None
        if ok:record=min([record,step]) if record is not None else step
        assert record and (not ok or h>0)
        sig= '' if base is None else 'no' if tag=='r0' else 'yes'
        count=sum(t for t in (h,extra,tent) if t) if ok else ''
        output.append([tag.upper(),r['model'],r['decision'],fmt(base),sig,fmt(displaced),fmt(first),fmt(second),fmt(step),gap(step),fmt(record),gap(record),h,extra,tent,count,ppm,fmt(new),more,angle,total,fmt(direct),r['network_sha256']])
    assert len({r[0] for r in output})==len(output)==len(raw)
    assert record==min(item['exit']['mm_s'] for item in lifts.values())
    with open(path,'w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n');writer.writerow(columns);writer.writerows(output)
    print('CURVE_PASS',len(raw),sum(bool(r[3]) for r in output),fmt(record),gap(record))
if __name__=='__main__':combine(P/'curve.csv')

