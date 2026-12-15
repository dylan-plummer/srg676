"""List the possible third matrices in a fixed catalogue with the required action."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from construct import *
from itertools import combinations, permutations, product
from collections import defaultdict

def keys(a,b):
    r = defaultdict(list)
    for i,x in enumerate(zip(a,b)):
        r[tuple(map(int,x))].append(i)
    return r

def candidates():
    cat = np.loadtxt(DATA / 'catalogue.txt',dtype=int).reshape(-1,13,13)
    r = np.array([0,-2,0,0,0,0,-2,-2,0,0,0,0,0])
    target = keys(r, r @ C[2])
    found = set()
    for c in cat:
        check_C(c)
        for T in combinations(range(13),3):
            x = np.zeros(13,dtype=int)
            x[list(T)] = -2
            y = keys(x,x@c)
            if y.keys()!=target.keys() or any(len(v)!=len(target[k]) for k,v in y.items()):
                continue
            ix = [i for key in target for i in target[key]]
            p = np.zeros(13,dtype=int)
            for choices in product(*(permutations(y[key]) for key in target)):
                p[ix] = [j for z in choices for j in z]
                D = c[p][:,p].astype(np.int8)
                found.add(D.tobytes())
    found.remove(C[2].astype(np.int8).tobytes())
    yield C[2]
    for s in sorted(found):
        D = np.frombuffer(s,dtype=np.int8).reshape(13,13).astype(int)
        assert np.array_equal(r @ D, r @ C[2])
        yield D

if __name__=='__main__':
    import random
    L=list(candidates())
    assert len(L) == 92016
    print('Distinct compatible third matrices',len(L))
    sub = [L[0]] + random.Random(676).sample(L[1:],127)
    with (DATA/'sample.txt').open('w') as f, (HERE/'graphs'/'sample.g6').open('wb') as out:
        for D in sub:
            print(''.join({0:'.',1:'1',2:'+',-2:'-'}[i]for i in D.flat),file=f)
            out.write(g6(graph(D)))
    print('Wrote 128 sample graphs, starting with the primary graph')
