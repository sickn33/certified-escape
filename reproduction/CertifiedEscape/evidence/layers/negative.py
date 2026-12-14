"""Mutation tests for the two-layer lower bound. Run on a private copy."""
from layers import *
from copy import deepcopy
def run():
    data,u=joins.read()
    path=json.loads(Path('improved.json').read_text())
    dt=Q(path['duration'])/4096; k=J[0]
    ref=[list(map(Q,v)) for v in path['knots'][k:k+2]]
    base=arc(*ref,dt)
    rows=json.loads(gzip.decompress(Path('two-weak.json.gz').read_bytes()))
    a,c=rows[0][:2];caps=join(data,u,'weak',0,dt*(J[1]-k),a)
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
    for i,tag in [(0,'dry'),(4,'wet'),(30,'tail'),(46,'short-cap'),(47,'long-cap')]:
        bad=mod(i,1,14*D)
        must(tag+'-drift',lambda:certify_piece(*bad,dt,base,0,caps))
        bad=mod(i,2,a[1][i][2]+1)
        must(tag+'-join',lambda:link(bad,c,False))
    for j in (0,1,10,20):
        bad=deepcopy(a);bad[0][j]=0
        must('slope-'+str(j),lambda:certify_piece(*bad,dt,base,0,caps))
    bad=deepcopy(a);bad[0].pop()
    must('missing-charge',lambda:shape(bad))
    bad=deepcopy(a);bad[1].pop(31)
    must('missing-terminal-mesh-point',lambda:shape(bad))
    bad=mod(1,0,2*D)
    must('mass-envelope',lambda:join(data,u,'weak',0,dt*(J[1]-k),bad))
    bad=mod(0,0,2*D)
    must('initial-dry',lambda:join(data,u,'weak',0,dt*(J[1]-k),bad))
    for tag in ('real10_0','real23_0'):
        bad=dict(data)
        bad[tag]=[int(tag[4:6])*10000+10,data[tag][1]]
        must(tag+'-too-little-time',lambda:join(bad,u,'weak',0,dt*(J[1]-k),a))
    bad=dict(data);bad['late0']=data['late0'][:-1]
    must('missing-launch-knot',lambda:joins.prep(bad,u,'late0'))
    old=data['strict'][1][2][78][4]
    data['strict'][1][2][78][4]='100'
    must('altered-inverse-command',lambda:joins.check(data,u,'strict',{78}))
    data['strict'][1][2][78][4]=old
    b=rows[0][-1];c=rows[1][0]
    link(b,c,True)
    c[1][21][0]+=1
    must('wet-discontinuity-at-reset',lambda:link(b,c,True))
    assert count==23
    print('PAIR_NEGATIVE_PASS',count)
if __name__=='__main__':run()
