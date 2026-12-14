"""Small adversarial mutations of the exact trajectory or its metadata."""
from verify import *
import copy
data=json.loads(Path('improved.json').read_text())
counter=0
def expect_rejection(mutator,kind=None):
    global counter
    experiment=copy.deepcopy(data)
    mutator(experiment)
    try:check(experiment)
    except AssertionError as error:
        if kind is not None:assert error.args[0][:2]==('nonpositive Bernstein control',kind)
        counter+=1
    else:raise RuntimeError('invalid witness accepted')
def knot(i,k,x):
    return lambda v:v['knots'][i].__setitem__(k,x)
expect_rejection(knot(1,2,'-4'),4)
expect_rejection(knot(1,0,'1.00001'),1)
expect_rejection(knot(-1,0,'0.99999'))
expect_rejection(knot(-1,1,'-2.9'))
expect_rejection(knot(-1,3,'0'))
expect_rejection(knot(0,1,'0.00001'))
expect_rejection(knot(0,0,'1'))
expect_rejection(lambda v:v['knots'].pop(17))
expect_rejection(lambda v:v.__setitem__('duration','-1'))
expect_rejection(knot(0,0,0.99999999))
print('Rejected all',counter,'trajectory mutations')
