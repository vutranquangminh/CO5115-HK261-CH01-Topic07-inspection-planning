"""Double-tree 2-approximation: MST -> double the edges -> Euler circuit -> shortcut.

The DFS preorder of the MST is exactly the Euler circuit of the doubled tree with repeated
vertices skipped, so no multigraph is built. The factor 2 holds when D is metric.
"""
from __future__ import annotations

import numpy as np
from scipy.sparse.csgraph import depth_first_order, minimum_spanning_tree


def mst_edges(D: np.ndarray):
    # scipy reads 0 as "no edge", so coincident points get a tiny positive weight
    W = D.copy()
    off = ~np.eye(len(D), dtype=bool)
    W[off & (W == 0)] = 1e-12
    T = minimum_spanning_tree(W)
    return T + T.T  # symmetric, so the DFS can walk both directions


def double_tree(D: np.ndarray, start: int = 0, counters: dict | None = None) -> list[int]:
    T = mst_edges(D)
    order, _ = depth_first_order(T, start, directed=False)
    if counters is not None:
        counters["mst_weight"] = float(T.sum() / 2)
    return order.tolist()
