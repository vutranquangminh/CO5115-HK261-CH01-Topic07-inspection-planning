"""Christofides 1.5-approximation: MST + minimum-weight perfect matching on the odd-degree
vertices -> Euler circuit -> shortcut.

The steps are assembled here (instead of calling nx.approximation.christofides) so the number of
odd vertices and the matching weight can be reported. networkx supplies only the matching and the
Euler circuit, which are infrastructure, not the algorithm under study.
"""
from __future__ import annotations

import networkx as nx
import numpy as np

from .double_tree import mst_edges


def christofides(D: np.ndarray, start: int = 0, counters: dict | None = None) -> list[int]:
    n = D.shape[0]
    T = mst_edges(D).tocoo()
    G = nx.MultiGraph()
    G.add_nodes_from(range(n))
    for u, v in zip(T.row, T.col):
        if u < v:
            G.add_edge(int(u), int(v), weight=D[u, v])

    odd = [v for v in G.nodes if G.degree(v) % 2 == 1]
    K = nx.Graph()
    for i, u in enumerate(odd):
        for v in odd[i + 1:]:
            K.add_edge(u, v, weight=D[u, v])
    M = nx.min_weight_matching(K, weight="weight")
    for u, v in M:
        G.add_edge(u, v, weight=D[u, v])

    tour, seen = [], set()
    for u, _ in nx.eulerian_circuit(G, source=start):
        if u not in seen:
            seen.add(u)
            tour.append(u)
    if counters is not None:
        counters["christofides_odd"] = len(odd)
        counters["christofides_matching"] = float(sum(D[u, v] for u, v in M))
    return tour
