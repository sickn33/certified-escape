"""Convert the released Bernstein array to an exact centered power array.
Only the integer centered coefficients are compiled. Check both source copies.
"""
import json,re,math,numpy as np
from pathlib import Path
from math import comb
from guardineq import model,Q,r,s,d,C
if not __debug__:raise RuntimeError('Assertions required')
def coeffs(data):
    assert data['deg']==[6,3,3] and len(data['w'])==112
    A=np.array(data['w'],object).reshape(7,4,4)
    for k,n in enumerate(data['deg']):
        M=np.zeros((n+1,n+1),object)
        for i in range(n+1):
            for j in range(i+1):
                for h in range(n-i+1):
                    M[j+h,i]+=(-1)**h*comb(n,i)*comb(i,j)*comb(n-i,h)
        A=np.moveaxis(np.tensordot(M,A,axes=(1,k)),0,k)
    assert max(map(abs,A.flat))<2**53
    return list(A.flat)
def check():
    data=json.loads(Path('k3.json').read_text())
    a=coeffs(data)
    for name in ['check.cpp','dual.cpp']:
        code=Path(name).read_text()
        assert code.count('static const double centered[112]={')==1
        text=code.split('static const double centered[112]={')[1].split('};')[0]
        v=[int(x) for x in text.split(',')]
        assert a==v
        assert 'I(centered[i])/4096000000000000.' in code
    # Invert the affine substitution and compare rational monomials independently.
    def decode(h):
        value=C.from_dict({(i//16,(i//4)%4,i%4):Q(y,4096*10**12) for i,y in enumerate(h)})
        return value.compose(2*r-1,2*s-1,2*d-1)
    orig=model(data)
    assert decode(a)==orig
    v[3]+=1
    assert decode(v)!=orig
    print('CENTERED_ARRAY_PASS',len(a),flush=True)
    return data
if __name__=='__main__':check()
