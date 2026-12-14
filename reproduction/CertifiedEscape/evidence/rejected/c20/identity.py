"""Rational polynomial identity check for the compiled guard and both partials.

Reads the restricted arithmetic expressions in shape.cpp and dual.cpp.
Rejects any unknown construct. Checks equality coefficient by coefficient.
"""
from angularproof import P,R,comb,json,Path,polynomial
import re,ast
if not __debug__:raise RuntimeError('Assertions required')
t=P({(1,0):R(1)});q=P({(0,1):R(1)})
def const(x):
    assert isinstance(x,ast.Constant)
    a=x.value
    assert type(a) in (int,float) and a==int(a) and abs(a)<2**53
    return R(int(a))
def expr(x,vals):
    if isinstance(x,ast.Name):return vals[x.id]
    if isinstance(x,ast.Constant):return P(const(x))
    if isinstance(x,ast.Call):
        assert isinstance(x.func,ast.Name) and not x.keywords
        if x.func.id=='T':
            assert len(x.args)==1 and const(x.args[0])==0
            return P(0)
        assert [v.id for v in x.args]==['t','q'] and x.func.id in ['extra0','extra1','extra2']
        return vals[x.func.id]
    assert isinstance(x,ast.BinOp)
    a=expr(x.left,vals)
    if isinstance(x.op,ast.Div):return a*(1/const(x.right))
    b=expr(x.right,vals)
    if isinstance(x.op,ast.Add):return a+b
    if isinstance(x.op,ast.Sub):return a-b
    assert isinstance(x.op,ast.Mult)
    return a*b
def parse(src,name,funcs):
    body=re.findall(r'template<class T> T '+name+r'\(T t,T q\)\{([^{}]*)\}',src)
    assert len(body)==1
    vals=dict(t=t,q=q,**funcs)
    items=[s.strip() for s in body[0].strip().split(';')]
    assert items[-1]=='' and items[-2].startswith('return ')
    for a in items[:-2]:
        assert a.startswith('T ')
        for v in a[2:].split(','):
            left,right=v.strip().split('=')
            assert left.isidentifier() and left not in vals
            vals[left]=expr(ast.parse(right,mode='eval').body,vals)
    result=expr(ast.parse(items[-2][7:],mode='eval').body,vals)
    return result
def verify():
    terms=json.loads(Path('extra.json').read_text())
    assert len(terms)==11 and len(set(tuple(x[:4]) for x in terms))==11
    extra=P(0)
    for i,j,k,h,w in terms:
        assert all(type(u)==int for u in (i,j,k,h,w))
        assert i+h==6 and j+k==9 and min(i,w)>0 and min(j,k,h)>=0
        value=P(R(w*comb(6,i)*comb(9,j),10**6))
        for x,m in zip((2*t,q,1-q,1-2*t),(i,j,k,h)):
            for _ in range(m):value=value*x
        extra+=value
    K=polynomial()
    for path,n in [('shape.cpp',3),('dual.cpp',1)]:
        src=Path(path).read_text()
        for i,b in enumerate(('bend','bend_t','bend_q')[:n]):
            name='extra'+str(i)
            val=parse(src,name,{})
            assert not (val-(extra if not i else extra.deriv(i-1))).v
            answer=parse(src,b,{name:val})
            assert not (answer-(K if not i else K.deriv(i-1))).v,(path,b)
    # A one-unit change to an integer numerator must be distinguishable.
    mutant=src.replace('68454.0','68455.0',1)
    assert mutant!=src and (parse(mutant,'extra0',{})-extra).v
    if __name__=='__main__':print('GUARD_IDENTITY_PASS',len(terms),'nonnegative increments, two partials, rejected modified coefficient')
if __name__=='__main__':verify()
