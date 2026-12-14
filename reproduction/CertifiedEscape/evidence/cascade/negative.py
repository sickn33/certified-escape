"""Negative controls checked in memory. The original source tables never change."""
from verify_arc import *
from copy import deepcopy
def run():
    data,u=joins.read()
    path=json.loads(Path('improved.json').read_text())
    dt=Q(path['duration'])/4096; k=J[0]
    ref=[list(map(Q,v)) for v in path['knots'][k:k+2]]
    base=arc(*ref,dt)
    rows=json.loads(gzip.decompress(Path('three-weak.json.gz').read_bytes()))
    mask,block=rows[0];a,c=block[:2]
    def open_arc(r=a,flags=mask,d=data):
        return join(d,u,'weak',0,dt*(J[1]-k),flags,r,None)
    caps=open_arc()
    certify_piece(*a,dt,base,0,caps)
    count=0
    def must(label,fun):
        nonlocal count
        try:fun()
        except AssertionError:
            print('REJECT',label)
            count+=1
        else:raise AssertionError(label+' accepted')
    def mod(i,j,v):
        b=deepcopy(a)
        b[1][i][j]=v
        return b
    for i,tag in [(0,'dry'),(4,'later-dry'),(6,'capped-dry'),(14,'interior1'),(37,'interior2'),(70,'tail'),(77,'first-cap'),(78,'middle-cap'),(79,'last-cap')]:
        bad=mod(i,1,14*D)
        must(tag+'-drift',lambda:certify_piece(*bad,dt,base,0,caps))
        bad=mod(i,2,a[1][i][2]+1)
        must(tag+'-join',lambda:link(bad,c))
        bad=mod(i,0,2*D)
        must(tag+'-input',lambda:open_arc(bad))
    for j in (0,1,2,3,4,5,6,7,18,30,31,42,50):
        bad=deepcopy(a);bad[0][j]=0
        must('slope-'+str(j),lambda:certify_piece(*bad,dt,base,0,caps))
    bad=deepcopy(a);bad[0].pop()
    must('missing-charge',lambda:shape(bad))
    bad=deepcopy(a);bad[1].pop(31)
    must('missing-terminal-mesh-point',lambda:shape(bad))
    for tag in ('real06_0','real10_0','real23_0'):
        bad=dict(data)
        bad[tag]=[int(tag[4:6])*10000+10,data[tag][1]]
        must(tag+'-too-little-time',lambda:open_arc(d=bad))
    bad=dict(data);bad['late0']=data['late0'][:-1]
    must('missing-launch-knot',lambda:joins.prep(bad,u,'late0'))
    old=data['strict0'][1][2][78][4]
    data['strict0'][1][2][78][4]='100'
    must('altered-inverse-command',lambda:joins.check(data,u,'strict0',{78}))
    data['strict0'][1][2][78][4]=old
    for group in range(2):
        bad=deepcopy(mask);bad[group][0]=0
        must('no-first-launch-'+str(group),lambda:open_arc(flags=bad))
        bad[group][0]=2
        must('nonbinary-selector-'+str(group),lambda:open_arc(flags=bad))
        bad[group].pop(0)
        must('short-selector-'+str(group),lambda:open_arc(flags=bad))
        def reset():
            for j in range(1,len(rows)):
                mode,arcs=rows[j]
                if 0 not in mode[group]:continue
                previous=rows[j-1][1][-1]
                tested=deepcopy(arcs[0])
                t0=mode[group].index(0)+(7,32)[group]
                tested[1][t0][0]=2*D
                must('continuation-increase-'+str(group),lambda:join(data,u,'weak',j,dt*(J[j+1]-J[j]),mode,tested,previous))
                return
            raise AssertionError('no continuation')
        reset()
    assert count==55
    print('CASCADE_NEGATIVE_PASS',count)
if __name__=='__main__':run()
