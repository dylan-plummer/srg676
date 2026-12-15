"""Numerical check of the displayed formulas of Sections 2 and 3 of the note: the action of H on (a, x, P+D, P-D);
W^2 = 25I - J; E_i acting as +-5 on the zero-mean functions of l_i^{+-} and as 0 on those of the other forms; the map on
the constants and its square; equation (3) on each single-form space; the recipe for eigenvectors for -26 in
Section 3; and the constants a, p, h, t, u in the proof of Lemma 3.1 (with d read from the note).
Random test vectors use numpy default_rng(676)."""
import sys
if not __debug__:
    raise RuntimeError("assertions are disabled; run without -O")
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rebuild import build, BLOCKS
C, E, W, H, M = build()
rng = np.random.default_rng(676)
I13 = np.eye(13); J25 = np.ones((25, 25)); one25 = np.ones(25)
K = np.kron(np.ones((13, 13)), np.eye(25)); B = np.kron(I13, np.eye(25) + J25)
for _ in range(5):
    a = rng.integers(-3, 4); x = rng.integers(-3, 4, 25).astype(float)
    P = rng.integers(-3, 4, 325).astype(float); D = rng.integers(-3, 4, 325).astype(float)
    y = H @ np.r_[a, x, P + D, P - D]
    a2, x2, u, w = y[0], y[1:26], y[26:351], y[351:]
    P2, D2 = (u + w) / 2, (u - w) / 2
    Pb, Db = P.reshape(13, 25).sum(0), D.reshape(13, 25).sum(0)          # bar: sum over the 13 indices
    assert np.isclose(a2, a + x.sum() + 2 * Db.sum())
    assert np.allclose(x2, a * one25 + J25 @ x + 2 * W @ Pb - 2 * Db)
    assert np.allclose(P2, np.tile(W @ x, 13) + B @ P + M @ D)
    assert np.allclose(D2, np.tile(a * one25 - x, 13) + M.T @ P + (2 * K - B) @ D)
print('action formulas of Section 2 hold on random vectors')
assert np.allclose(W @ W, 25 * np.eye(25) - J25)
pts = [(u, v) for u in range(5) for v in range(5)]
forms = [((1, 0), (0, 1)), ((1, 1), (1, 4)), ((1, 2), (1, 3))]
for i, (fp, fm) in enumerate(forms):
    for sgn, f in ((5, fp), (-5, fm)):
        for t in range(1, 5):                    # zero-mean functions of f: chi(f(z)) - mean, real parts suffice
            vec = np.array([np.cos(2 * np.pi * t * ((f[0] * z[0] + f[1] * z[1]) % 5) / 5) for z in pts])
            for j in range(3):
                assert np.allclose(E[j] @ vec, (sgn if j == i else 0) * vec), (i, j)
print('W^2 = 25I - J; E_i = +5 / -5 on the functions of l_i^+ / l_i^-, and 0 on those of the other forms')

o13, o25 = np.ones(13), np.ones(25)
vec = lambda a, x, P, D: np.r_[a, x, (P + D).ravel(), (P - D).ravel()]       # P, D: 13 x 25, copy-major
def split(y):
    u, w = y[26:351].reshape(13, 25), y[351:].reshape(13, 25)
    return y[0], y[1:26], (u + w) / 2, (u - w) / 2
for _ in range(3):                                   # the map on the constants
    a, u = rng.normal(), rng.normal(); p, h = rng.normal(size=13), rng.normal(size=13); t = h.sum()
    a2, x2, P2, D2 = split(H @ vec(a, u * o25, np.outer(p, o25), np.outer(h, o25)))
    assert np.isclose(a2, a + 25 * u + 50 * t) and np.allclose(x2, (a + 25 * u - 2 * t) * o25)
    assert np.allclose(P2, np.outer(26 * p, o25)) and np.allclose(D2, np.outer((a - u + 2 * t) * o13 - 26 * h, o25))
N3 = np.array([[1, 25, 50], [1, 25, -2], [13, -13, 0]])
assert (N3 @ N3 == 676 * np.eye(3)).all()            # (a, u, t) -> (a', u', t') squares to 676
print('the map on the constants and its square')
for i, (fp, fm) in enumerate(forms):                 # equation (3) and the -26 recipe on each single-form space
    for rho, f in ((5, fp), (-5, fm)):
        phi = np.array([np.cos(2 * np.pi * ((f[0] * z[0] + f[1] * z[1]) % 5) / 5) for z in pts])
        Ci = C[i]
        for _ in range(2):
            x, p, h = rng.normal(), rng.normal(size=13), rng.normal(size=13)
            a2, x2, P2, D2 = split(H @ vec(0, x * phi, np.outer(p, phi), np.outer(h, phi)))
            assert np.isclose(a2, 0) and np.allclose(x2, (2 * rho * p.sum() - 2 * h.sum()) * phi)
            assert np.allclose(P2, np.outer(rho * x * o13 + p + rho * Ci @ h, phi))
            assert np.allclose(D2, np.outer(-x * o13 + rho * Ci.T @ p + 2 * h.sum() * o13 - h, phi))
            assert np.allclose(Ci @ Ci.T, 27 * np.eye(13) - 2) and np.allclose(Ci.T @ Ci, 27 * np.eye(13) - 2)
            hh = -rho / 25 * Ci.T @ p; xx = 2 * hh.sum()
            v = vec(0, xx * phi, np.outer(p, phi), np.outer(hh, phi))
            assert np.allclose(H @ v, -26 * v)
print('equation (3) on all six single-form spaces, and the recipe for eigenvectors for -26')
d = np.array([int(t) for t in next(b for b in BLOCKS if b[0].split()[0] == 'r1')[-1].split()[1:]])
assert d.sum() == -13
v = vec(1, -1 / 25 * o25, np.zeros((13, 25)), np.outer(d / 25, o25))      # a = 1, xi = -1/25, p = 0, h = delta/25
assert np.allclose(H @ v, -26 * v)
print('the constants a = 1, p = 0, h = delta/25, t = -13/25, xi = -1/25 of Lemma 3.1 give an eigenvector for -26')
