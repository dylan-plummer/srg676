"""An independent Python 3.10+ audit using only standard library code."""
from pathlib import Path
from collections import Counter
from itertools import combinations, product
from hashlib import sha256

if not __debug__:
    raise RuntimeError("Enable assertions for this audit")
ROOT = Path(__file__).resolve().parent.parent   # repository root (data/, graphs/)
n = 676
mask = (1 << n) - 1

def parse(line):
    b = line.rstrip(b'\r\n')
    assert len(b) == 38029 and b[0] == 126 and all(63 <= c <= 126 for c in b)
    assert sum((b[i]-63) << (6*(3-i)) for i in [1,2,3]) == n
    rows = [0]*n
    z = 0
    for j in range(n):
        for i in range(j):
            if (b[4+z//6]-63) & (32 >> (z%6)):
                rows[i] |= 1 << j
                rows[j] |= 1 << i
            z += 1
    assert z == 228150
    return rows

def verify(rows, k, lam, mu):
    assert len(rows)==n and all(row.bit_count()==k for row in rows)
    tab = Counter()
    for i,a in enumerate(rows):
        assert not ((a >> i) & 1)
        for j,b in enumerate(rows[:i]):
            link = (a >> j) & 1
            assert link == ((b >> i) & 1)
            count = (a & b).bit_count()
            assert count == (lam if link else mu), (i,j,count)
            tab[link,count] += 1
    assert sum(tab.values()) == 228150
    print((n,k,lam,mu), 'pair counts', dict(tab))

def raw(j):
    key = {'1':1, '.':0, '-':-2, '+':2}
    return [[key[t] for t in s] for s in (ROOT/'data'/f'C{j}.txt').read_text().split()]

def entry(i,j):
    # Evaluate one entry of the unswitched matrix using differences of coordinates.
    if i == 0:
        return -1 if j >= 351 else 1
    a,p=divmod(i-1,25)
    b,q=divmod(j-1,25)
    u,v = (p//5-q//5)%5,(p%5-q%5)%5
    if a==b==0:
        return 1
    same = (p==q)
    if not same:
        for h,w in enumerate((u,v,u+v,u-v,u+2*v,u-2*v)):
            if not w%5:
                c = T[h//2]
                m = (-1)**(h%2)
                break
    if a==0:
        return (-1 if b<=13 else 1) if same else m
    r,s = divmod(a-1,13)
    t,l = divmod(b-1,13)
    if same:
        return 1 if r==t or s==l else -1
    if s==l:
        return m*(-1)**r if r==t else 1
    if c[s][l]:
        return m*(-1)**t * (c[s][l]//2)
    return m*(-1)**r * (c[l][s]//2)

def match(rows):
    word=''.join((ROOT/'data'/'e.txt').read_text().split())
    assert len(word)==n and set(word)==set('+-')
    sign=[1 if t=='+' else -1 for t in word]
    R=(ROOT/'data'/'R.txt').read_text().splitlines()
    assert len(R)==n and all(len(r)==n for r in R)
    for i in range(n):
        assert R[i]==''.join('+' if i==j or (rows[i]>>j)&1 else '-' for j in range(n))
        for j in range(i,n):
            assert entry(i,j)*sign[i]*sign[j] == (1 if i==j or (rows[i]>>j)&1 else -1)
    print('Direct evaluation agrees with all 228826 upper triangular entries including the diagonal')

def automorphisms(rows):
    # The simultaneous negation fixes the first point and 27 affine origins.
    neg = [0] + [1+25*h+5*((-x)%5)+(-y)%5 for h,x,y in product(range(27),range(5),range(5))]
    assert any(i!=j for i,j in enumerate(neg))
    for i,j in combinations(range(n),2):
        assert rows[i]>>j&1 == rows[neg[i]]>>neg[j]&1
    # Count each K4 through i by the increasing triple of its remaining vertices.
    through=[]
    for row in rows:
        t=0
        while row:
            low=row & -row
            row ^= low
            common = row & rows[low.bit_length()-1]
            while common:
                low=common & -common
                common ^= low
                t += (common & rows[low.bit_length()-1]).bit_count()
        through.append(t)
    count=Counter(through)
    w=next(i for i in range(n) if count[through[i]]==2 and neg[i]!=i)
    colors=[(x,i==w) for i,x in enumerate(through)]
    for _ in range(10):
        bins={}
        for i,c in enumerate(colors):
            bins[c]=bins.get(c,0)|(1<<i)
        if len(bins)==n:
            break
        key={}
        colors=[key.setdefault((c,tuple((rows[i]&v).bit_count() for v in bins.values())),len(key))
                for i,c in enumerate(colors)]
    assert len(set(colors))==n
    assert sum(through)%4==0
    print('K4 total',sum(through)//4,'and distinct vertex counts',len(count))
    print('Vertex',w,'has orbit size two and trivial stabilizer by color refinement. Aut has order two.')

if __name__=='__main__':
    T=list(map(raw,[1,2,3]))
    lines=[(ROOT/'graphs'/name).read_bytes() for name in
           ('srg676_324_154_156.g6','srg676_351_182_182.g6')]
    a,b=map(parse,lines)
    verify(a,324,154,156)
    verify(b,351,182,182)
    assert all((x^y)==(mask^(1<<i)) for i,(x,y) in enumerate(zip(a,b)))
    assert lines[0] == (ROOT/'graphs'/'sample.g6').read_bytes().splitlines(keepends=True)[0]
    match(a)
    automorphisms(a)
    for line in lines:
        print('SHA256',sha256(line).hexdigest())
