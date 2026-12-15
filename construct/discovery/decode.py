"""Map a raw search hit to the coordinates used in the construction."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from certificate import C, r, s, d, DATA, certificate

def decode(path):
    cat = np.loadtxt(DATA / 'catalogue.txt', dtype=int).reshape(-1,13,13)
    it = iter(Path(path).read_text().splitlines())
    assert next(it) == "POTENTIAL 1"
    def row():
        return np.array(list(map(int, next(it).split())))
    v1,y1,v2,y2 = (row() for _ in range(4))
    A = cat[int(next(it))]
    s1,p1,r1,f1 = (row() for _ in range(4))
    B = cat[int(next(it))]
    s2,p2,r2,f2 = (row() for _ in range(4))
    perm = row()
    assert sorted(perm) == list(range(13))
    p2,s2,r2,f2 = (x[perm] for x in [p2,s2,r2,f2])
    w,b,q1,q2,q3,f3 = (row() for _ in range(6))
    occupied = int(next(it))
    D = cat[int(next(it))]
    r3 = row()
    free = list(range(13))
    p3 = []
    for i in range(13):
        j = next(j for j in free if (r3 @ D)[j] == f3[i]
                 and (r3[j]!=0) == bool((1<<i)&occupied))
        p3.append(j)
        free.remove(j)
    assert all(sorted(p)==list(range(13)) for p in [p1,p2,p3])
    matrices = np.stack((A[p1][:,p1],B[p2][:,p2],D[p3][:,p3]))
    assert np.array_equal(matrices,C)
    assert np.array_equal(r, np.stack([r1,r2,r3[p3]]))
    assert np.array_equal(s, np.stack([s1,s2,s2*0]))
    assert np.array_equal(d,5*b-2*w)
    assert np.array_equal(s[0]@C[0],v1) and np.array_equal(s[1]@C[1],v2)
    assert np.array_equal(v1+2*v2,5*y1) and np.array_equal(2*v1-v2,5*y2)
    for i,(f,q) in enumerate(zip((f1,f2,f3),(q1,q2,q3))):
        assert np.array_equal(r[i]@C[i], f)
        assert np.array_equal(f-5*q,w)
    print("Recovered the three tournament matrices and all seven certificate vectors.")
    certificate()

if __name__=='__main__':
    decode(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('hit.txt'))
