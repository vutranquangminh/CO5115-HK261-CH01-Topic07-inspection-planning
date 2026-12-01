"""Vertex Cover <=_p Set Cover, used in the NP-hardness argument and unit-tested.

Graph G = (U, E) -> universe E (one 'triangle' per edge, unit area),
one 'viewpoint' per vertex u that sees exactly the edges incident to u.
G has a vertex cover of size k  <=>  the instance has a set cover of size k.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from .instance import SetCoverInstance


def vertex_cover_to_set_cover(num_vertices: int, edges) -> SetCoverInstance:
    edges = list(edges)
    rows, cols = [], []
    for j, (u, v) in enumerate(edges):
        rows += [u, v]
        cols += [j, j]
    vis = sp.csr_matrix((np.ones(len(rows), dtype=bool), (rows, cols)),
                        shape=(num_vertices, len(edges)))
    return SetCoverInstance(vis, np.ones(len(edges)))
