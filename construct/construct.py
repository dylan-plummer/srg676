"""Construct the negative type RSHCD and both graphs. Requires NumPy only."""
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent.parent   # repository root (data/, graphs/)
DATA = HERE / "data"
I = np.eye(25, dtype=np.int64)
f = np.ones((1,25), dtype=np.int64)
g = np.ones((1,325), dtype=np.int64)
K = np.kron(np.ones((13,13), dtype=np.int64), I)
G = np.kron(np.eye(13, dtype=np.int64), I+1) - K

def read_C(j):
    key = {'.': 0, '1': 1, '+': 2, '-': -2}
    return np.array([[key[x] for x in s] for s in (DATA / f"C{j}.txt").read_text().split()])

def check_C(c):
    assert c.shape == (13,13)
    assert np.all(c.diagonal()==1)
    assert np.all(np.isin(c,[-2,0,1,2]))
    assert np.all((abs(c)+abs(c.T)) == 2)
    assert np.all(c.sum(axis=0)==1) and np.all(c.sum(axis=1)==1)
    assert np.array_equal(c @ c.T, 27*np.eye(13,dtype=int)-2)

C = np.stack([read_C(i) for i in (1,2,3)])
e = np.array([{'+':1,'-':-1}[x] for x in ''.join((DATA / 'e.txt').read_text().split())])
forms = np.array([[1,0],[0,1],[1,1],[1,-1],[1,2],[1,-2]])
labels = (forms @ np.indices((5,5)).reshape(2,25)) % 5
dirs = (labels[:,:,None] == labels[:,None,:]).astype(np.int64)
E = dirs[::2]-dirs[1::2]
W = E.sum(axis=0)
F1 = np.tile(W-I, (1,13))
F2 = np.tile(W+I, (1,13))

def hadamard(C3=C[2]):
    mats = (C[0],C[1],C3)
    for c in mats:
        check_C(c)
    M = sum(np.kron(c,x) for c,x in zip(mats,E))
    assert not np.any((M+M.T)%2)
    S = (M+M.T)//2
    T = (M-M.T)//2
    return np.block([[np.ones((1,1), dtype=int), f, g, -g],
                     [f.T, I*0+1, F1, F2],
                     [g.T, F1.T, K+S, G-T],
                     [-g.T, F2.T, G+T, K-S]])

def graph(C3=C[2]):
    H = hadamard(C3)
    assert np.all(abs(H)==1) and np.array_equal(H,H.T)
    assert np.all(H.diagonal()==1) and np.all(H.sum(1)==26)
    assert np.array_equal(H @ e, -26*e)
    return ((1 + H*e[None,:]*e[:,None])//2 - np.eye(676,dtype=int)).astype('uint8')

def g6(A):
    n = len(A)
    assert 63 <= n <= 258047
    header = bytes([126,63+(n>>12),63+((n>>6)&63),63+(n&63)])
    x = A[np.tril_indices(n,-1)].astype(np.uint8)
    x = np.pad(x, (0, -len(x)%6)).reshape(-1,6)
    return header + (63+x@np.array([32,16,8,4,2,1],dtype='uint8')).tobytes() + b'\n'

def build():
    H = hadamard()
    assert np.array_equal(H @ H, 676*np.eye(676,dtype=int))
    print("Symmetric Hadamard matrix of order 676 with diagonal +1")
    print("Initial row sum +26, switched row sum -26")
    A = graph().astype(np.int64)
    R = 2*(A+np.eye(676,dtype=int))-1
    assert np.all(R.sum(axis=1)==-26)
    (HERE/'data'/'R.txt').write_text(''.join(
        ''.join('+' if x==1 else '-' for x in row)+'\n' for row in R))
    for X,k,a,b in [(A,324,154,156),(1-np.eye(676,dtype=int)-A,351,182,182)]:
        assert X.min()==0 and X.max()==1 and not X.diagonal().any()
        assert np.array_equal(X,X.T) and np.all(X.sum(1)==k)
        assert np.array_equal(X @ X, (k-b)*np.eye(676,dtype=int)+(a-b)*X+b)
        name=f'srg676_{k}_{a}_{b}.g6'
        (HERE / "graphs" / name).write_bytes(g6(X))
        print(name, "passed")
if __name__=="__main__":
    build()
