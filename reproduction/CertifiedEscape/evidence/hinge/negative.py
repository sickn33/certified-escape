"""Mutation tests for the hinge bound. Use the exact same entry points as replay."""
import copy,json,gzip,sys
from fractions import Fraction
from pathlib import Path
from check_all import validate
import intervals,second
if not __debug__:raise RuntimeError('Assertions required')
def rejected(label,call):
    try:call()
    except (AssertionError,ValueError,RuntimeError,IndexError):
        print('REJECT',label,flush=True)
        return
    raise RuntimeError('unexpected acceptance '+label)
def main():
    plan=[tuple(map(int,row.split(','))) for row in Path('plan.csv').read_text().splitlines()]
    validate(plan)
    tests={'drop-infinite':plan[:-1],'drop-first':plan[1:],'hole':plan[:2]+plan[3:],
           'duplicate':plan[:2]+plan[1:],'reorder':[plan[1],plan[0]]+plan[2:],
           'bad-cut':plan[:-1]+[(230001,-1)],'overlap':plan[:1]+[(9999,plan[1][1])]+plan[2:]}
    for tag,obj in tests.items():rejected(tag,lambda:validate(obj))
    ref=json.load(open('improved.json'))
    def check(i,tag,fn):
        data=json.load(gzip.open('segments/part%03d.json.gz'%i))
        left,right=plan[i];fn(data)
        for label,checker in [('B',intervals.verify),('P',second.audit)]:
            rejected(tag+'-'+label,lambda:checker(ref,data,left,right))
    check(0,'wrong-start',lambda obj:obj['launch']['knots'][0].__setitem__(1,'1/10'))
    check(0,'loss-of-thrust',lambda obj:obj['launch']['knots'][17].__setitem__(4,'3'))
    check(0,'dry-end-overreach',lambda obj:obj['stages'][0]['scales'][0].__setitem__(0,'3'))
    check(0,'missing-outward',lambda obj:obj['stages'][0]['scales'].pop())
    check(0,'alter-plateau',lambda obj:obj['stages'][0]['scales'][2].__setitem__(2,'7/8'))
    check(1,'wrong-direction',lambda obj:obj['stages'][0]['high']['knots'][-1].__setitem__(3,'1'))
    check(1,'dry-jump',lambda obj:obj['stages'][1]['scales'][0].__setitem__(0,'9/8'))
    check(1,'bad-derivative',lambda obj:obj['stages'][0]['scales'][17].__setitem__(1,'-30'))
    check(1,'skip-stage',lambda obj:obj['stages'].pop(1))
    check(1,'negative-speed',lambda obj:obj['stages'][0]['scales'][2].__setitem__(2,'-1/2'))
    check(len(plan)-1,'nonphysical-time',lambda obj:obj['stages'][0]['high'].__setitem__('duration','5'))
    print('NEGATIVE_PASS',len(tests)+2*11)
if __name__=='__main__':main()
