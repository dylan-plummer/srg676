"""Independent rebuild of RSHCD(676,-) and the two graphs from the note (note/srg676.tex) only.
Reads C_1..C_3, the vectors r, s, d and the table of values from the verbatim blocks of the note.
Vertex order: the single point, L, then the two blocks of 13 copies of L; L in the order 5u+v, copy-major as in C (x) E.
Checks (1) for C_1..C_3, Lemma 2.1 (H symmetric +-1, diagonal 1, H1 = 26*1, H^2 = 676I), Lemma 3.1 (e is +-1, agrees
with the table, He = -26e), R and the srg identities, and compares entry for entry with data/C*.txt, data/e.txt,
data/R.txt, both graph files and the first graph of graphs/sample.g6."""
import sys, re
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from g6io import g6  # noqa: E402

TEX = (ROOT / 'note' / 'srg676.tex').read_text()
PTS = [(u, v) for u in range(5) for v in range(5)]                 # point (u,v) has index 5u+v
FORMS = [((1, 0), (0, 1)), ((1, 1), (1, 4)), ((1, 2), (1, 3))]     # (u,v), (u+v,u-v), (u+2v,u-2v)
ell = lambda f, z: (f[0] * z[0] + f[1] * z[1]) % 5


def verbatim_blocks():
    out, pos = [], 0
    while True:
        i = TEX.find(r'\begin{verbatim}', pos)
        if i < 0:
            return out
        j = TEX.index(r'\end{verbatim}', i)
        out.append([l for l in TEX[i + 16:j].split('\n') if l.strip()])
        pos = j


BLOCKS = verbatim_blocks()


def tournaments():
    blk = BLOCKS[0]
    assert len(blk) == 13
    val = {'.': 0, '1': 1, '+': 2, '-': -2}
    return [np.array([[val[ch] for ch in line.split()[i]] for line in blk]) for i in range(3)]


def build():
    C = tournaments()
    E = []
    for fp, fm in FORMS:
        Ei = np.zeros((25, 25), dtype=int)
        for a, z in enumerate(PTS):
            for b, w in enumerate(PTS):
                dz = ((z[0] - w[0]) % 5, (z[1] - w[1]) % 5)
                Ei[a, b] = int(ell(fp, dz) == 0) - int(ell(fm, dz) == 0)
        E.append(Ei)
    W = sum(E)
    I25, J25, I13, J13 = np.eye(25, dtype=int), np.ones((25, 25), dtype=int), np.eye(13, dtype=int), np.ones((13, 13), dtype=int)
    M = sum(np.kron(C[i], E[i]) for i in range(3))
    S, T = (M + M.T) // 2, (M - M.T) // 2
    K = np.kron(J13, I25); B = np.kron(I13, I25 + J25); G = B - K
    Fm = np.kron(np.ones((1, 13), dtype=int), W - I25); Fp = np.kron(np.ones((1, 13), dtype=int), W + I25)
    f = np.ones((1, 25), dtype=int); g = np.ones((1, 325), dtype=int)
    H = np.block([[np.ones((1, 1), dtype=int), f, g, -g], [f.T, J25, Fm, Fp],
                  [g.T, Fm.T, K + S, G - T], [-g.T, Fp.T, G + T, K - S]])
    return C, E, W, H, M


def sign_vector(C):
    data = next(b for b in BLOCKS if b[0].split()[0] == 'r1')
    rows = {l.split()[0]: [int(t) for t in l.split()[1:]] for l in data}
    assert sorted(rows) == ['delta', 'r1', 'r2', 'r3', 's1', 's2', 's3'] and all(len(v) == 13 for v in rows.values())
    r = [rows[f'r{i}'] for i in (1, 2, 3)]; s = [rows[f's{i}'] for i in (1, 2, 3)]; d = rows['delta']

    def U(i, t):
        t %= 5
        if t == 0: return [Fr(-2 * x) for x in r[i]]
        sg = 1 if t in (1, 4) else -1
        return [Fr(r[i][k] + sg * 5 * s[i][k], 2) for k in range(13)]
    Pz, Dz = [], []
    for z in PTS:
        P = [Fr(0)] * 13; Ds = [Fr(0)] * 13
        for i, (fp, fm) in enumerate(FORMS):
            up, um = U(i, ell(fp, z)), U(i, ell(fm, z))
            P = [P[k] + (up[k] - um[k]) / 5 for k in range(13)]
            v = [up[k] + um[k] for k in range(13)]
            Ds = [Ds[k] + sum(int(C[i][j, k]) * v[j] for j in range(13)) for k in range(13)]
        Pz.append(P); Dz.append([(d[k] - Ds[k]) / 25 for k in range(13)])
    e = [Fr(1)] + [1 + 2 * sum(D) for D in Dz]
    e += [Pz[a][j] + Dz[a][j] for j in range(13) for a in range(25)]
    e += [Pz[a][j] - Dz[a][j] for j in range(13) for a in range(25)]
    assert all(t in (1, -1) for t in e), 'Lemma 3.1: e is not a +-1 vector'
    # compare with the table of values in the proof of Lemma 3.1 (one representative z of each class +-z)
    table = next(b for b in BLOCKS if b[0].startswith('(0,0)'))
    assert len(table) == 13
    code = {'P': (1, 0), 'p': (-1, 0), 'D': (0, 1), 'd': (0, -1)}
    for line in table:
        zs, word, xs = line.split()
        u, v = map(int, zs.strip('()').split(','))
        for z in ((u, v), ((-u) % 5, (-v) % 5)):
            a = 5 * z[0] + z[1]
            assert [code[c] for c in word] == [(int(Pz[a][j]), int(Dz[a][j])) for j in range(13)]
            assert int(xs) == int(e[1 + a])
    assert sorted({min((5 * u + v), 5 * ((-u) % 5) + (-v) % 5) for u in range(5) for v in range(5)}) == \
        sorted(5 * int(l.split()[0].strip('()').split(',')[0]) + int(l.split()[0].strip('()').split(',')[1]) for l in table)
    return np.array([int(t) for t in e])


def main():
    C, E, W, H, M = build()
    o13 = np.ones(13, dtype=int)
    for Ci in C:
        off = (Ci != 0) & ~np.eye(13, dtype=bool)
        assert (np.diag(Ci) == 1).all() and ((off | off.T) & ~np.eye(13, dtype=bool) == ~np.eye(13, dtype=bool)).all()
        assert not (off & off.T).any()
        assert (Ci @ o13 == o13).all() and (Ci.T @ o13 == o13).all()
        assert (Ci @ Ci.T == 27 * np.eye(13, dtype=int) - 2).all() and (Ci.T @ Ci == 27 * np.eye(13, dtype=int) - 2).all()
    print('(1) holds for C_1, C_2, C_3')
    assert (W @ W == 25 * np.eye(25, dtype=int) - 1).all() and (W == W.T).all() and (np.diag(W) == 0).all()
    I = np.eye(676, dtype=int); J = np.ones((676, 676), dtype=int)
    assert (H == H.T).all() and (np.abs(H) == 1).all() and (np.diag(H) == 1).all()
    assert (H.sum(1) == 26).all() and (H @ H == 676 * I).all()
    print('Lemma 2.1: H symmetric +-1, diagonal +1, H1 = 26*1, H^2 = 676 I')
    e = sign_vector(C)
    assert (H @ e == -26 * e).all()
    print('Lemma 3.1: e is a +-1 vector, agrees with the table of values, and He = -26 e')
    R = np.diag(e) @ H @ np.diag(e)
    A = (J + R) // 2 - I
    assert (R.sum(1) == -26).all() and (A.sum(1) == 324).all() and (A @ A == 168 * I - 2 * A + 156 * J).all()
    Ac = J - I - A
    Nc = (J - R) // 2                     # complement adjacency (zero diagonal), incidence of the 2-(676,351,182) design
    assert (Nc == Ac).all() and (Nc @ Nc == 169 * I + 182 * J).all()
    print('Theorem 1.1: srg(676,324,154,156); complement srg(676,351,182,182) with square 169I + 182J')
    assert (g6(ROOT / 'graphs' / 'srg676_324_154_156.g6') == A).all()
    assert (g6(ROOT / 'graphs' / 'srg676_351_182_182.g6') == Ac).all()
    lines = [l.strip() for l in open(ROOT / 'data' / 'R.txt') if l.strip()]
    assert len(lines) == 676 and all(len(l) == 676 and set(l) <= set('+-') for l in lines)
    Rf = np.array([[1 if c == '+' else -1 for c in l] for l in lines])
    assert (Rf == R).all()
    first = open(ROOT / 'graphs' / 'sample.g6', 'rb').readline()
    tmp = HERE / '.first_sample.g6'
    tmp.write_bytes(first)
    try:
        assert (g6(tmp) == A).all()
    finally:
        tmp.unlink()
    sym = {'.': 0, '1': 1, '+': 2, '-': -2}
    for i in range(3):
        Cf = np.array([[sym[c] for c in l.strip()] for l in open(ROOT / 'data' / f'C{i + 1}.txt') if l.strip()])
        assert (Cf == C[i]).all()
    ef = ''.join(open(ROOT / 'data' / 'e.txt').read().split())
    assert len(ef) == 676 and [1 if c == '+' else -1 for c in ef] == list(e)
    print('C_1..C_3, e, R, both graph files and the first sample graph match the rebuild entry for entry')
    return A


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions are disabled; run without -O')
    main()
    print('rebuild OK')
