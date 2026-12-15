"""Section 2: structure of the signed tournaments C_1, C_2, C_3 (read from the note): C = I + 2N with N a regular
tournament of out-degree 6, three positive and three negative out-arcs and in-arcs at every vertex; C_1 and C_2 are
isomorphic as signed tournaments, C_3 is not (also not to -C); automorphism groups of orders 1, 1, 3.
Needs numpy and networkx."""
import sys
if not __debug__:
    raise RuntimeError('assertions are disabled; run without -O')
from pathlib import Path
import numpy as np
import networkx as nx
from networkx.algorithms.isomorphism import DiGraphMatcher
sys.path.insert(0, str(Path(__file__).resolve().parent))
from rebuild import tournaments  # noqa: E402

C = tournaments()
off = ~np.eye(13, dtype=bool)
for Ci in C:
    N = (Ci - np.eye(13, dtype=int)) // 2
    assert ((N != 0) == ((N != 0) & off)).all() and (((N != 0) | (N.T != 0)) == off).all() and not ((N != 0) & (N.T != 0)).any()
    assert ((N != 0).sum(1) == 6).all() and ((N == 1).sum(1) == 3).all() and ((N == -1).sum(1) == 3).all()
    assert ((N == 1).sum(0) == 3).all() and ((N == -1).sum(0) == 3).all()


def dg(M):
    G = nx.DiGraph(); G.add_nodes_from(range(13))
    G.add_edges_from((j, k, {'s': int(M[j, k])}) for j in range(13) for k in range(13) if j != k and M[j, k])
    return G


em = lambda a, b: a['s'] == b['s']
G = [dg(M) for M in C]
neg = [dg(np.where(np.eye(13, dtype=bool), 1, -M)) for M in C]
auts = [sum(1 for _ in DiGraphMatcher(g, g, edge_match=em).isomorphisms_iter()) for g in G]
assert auts == [1, 1, 3]
assert DiGraphMatcher(G[0], G[1], edge_match=em).is_isomorphic()
for i in (0, 1):
    assert not DiGraphMatcher(G[i], G[2], edge_match=em).is_isomorphic()
    assert not DiGraphMatcher(G[i], neg[2], edge_match=em).is_isomorphic()
print('C_i = I + 2N, N a regular tournament of out-degree 6 with 3 + 3 signed arcs at every vertex; '
      'C_1 ~ C_2, C_3 not equivalent to either (or to their negatives); |Aut| = 1, 1, 3')
