"""Rebuild e from the direction data, including the 13 rows in the note."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from construct import *
r = np.array([[0,0,0,2,0,-2,0,2,0,-1,-2,0,0],
              [0,0,0,0,0,2,2,0,-1,0,1,-1,1],
              [0,-2,0,0,0,0,-2,-2,0,0,0,0,0]])
s = np.array([[0,0,0,0,0,0,0,0,0,1,0,0,0],
              [0,0,0,0,0,0,0,0,1,0,1,1,-1],
              [0,0,0,0,0,0,0,0,0,0,0,0,0]])
d = np.array([-17,9,7,-15,23,-9,9,7,-3,-11,-5,-5,-3])
def certificate():
    P = np.zeros((13,25),dtype=int)
    D = np.tile(d[:,None],(1,25))
    for i in range(3):
        u,v = r[i],s[i]
        F = np.stack([-4*u,u+5*v,u-5*v,u-5*v,u+5*v],axis=1)
        assert not np.any(F%2)
        left,right = (F[:,j]//2 for j in labels[2*i:2*i+2])
        P += left-right
        D -= C[i].T @ (left+right)
    assert not np.any(P%5) and not np.any(D%25)
    P //= 5
    D //= 25
    X = 1+2*D.sum(axis=0)
    assert (abs(P)+abs(D)==1).all() and (abs(X)==1).all()
    assert np.array_equal(e,np.r_[1,X,(P+D).ravel(),(P-D).ravel()])
    for j in [0,1,2,*range(5,15)]:
        txt = ''.join(('P' if p>0 else 'p') if p else ('D' if t>0 else 'd') for p,t in zip(P[:,j],D[:,j]))
        print(f'({j//5},{j%5}) {txt} {X[j]:+d}')
if __name__=='__main__':
    certificate()
