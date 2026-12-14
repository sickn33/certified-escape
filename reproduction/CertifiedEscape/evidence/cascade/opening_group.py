"""Evaluate the independent launch proof for one of the seven starting knots."""
import sys
import other
if not __debug__:raise RuntimeError('Assertions required')
def proof(j):
    assert 0<=j<7
    data,knots,dt=other.load()
    names=['strict','weak','late','real06_','real10_','real23_']
    assert set(data)=={name+str(k) for name in names for k in range(7)}
    result=[other.launch(data,knots,s+str(j)) for s in names]
    assert result==[(s+str(j),7 if i<3 else 1,768) for i,s in enumerate(names)]
    print('ALT_GROUP_PASS',j,sum(r[2] for r in result),sum(r[1] for r in result))
if __name__=='__main__':proof(int(sys.argv[1]))
