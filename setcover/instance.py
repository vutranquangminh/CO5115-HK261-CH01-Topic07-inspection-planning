"""Partial set cover instance built from the visibility matrix Vis.

Notation (shared with the report):
    V  : candidate viewpoints, |V| = m (rows of Vis)
    F  : mesh triangles, |F| = n (columns of Vis)
    Vis[v, f] = 1  iff triangle f passes all four visibility checks from v
    a_f        : area of triangle f
    F_cov      : triangles seen by at least one candidate (coverable)
    tau        : required fraction of the coverable area, 0 < tau <= 1
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp


@dataclass
class SetCoverInstance:
    vis: sp.csr_matrix                 # m x n, boolean
    area: np.ndarray                   # n, float, > 0
    vis_csc: sp.csc_matrix = field(init=False, repr=False)

    def __post_init__(self) -> None:
        vis = sp.csr_matrix(self.vis, dtype=bool)
        vis.sum_duplicates()
        vis.eliminate_zeros()
        vis.sort_indices()
        self.vis = vis
        self.area = np.asarray(self.area, dtype=float)
        if self.area.shape != (vis.shape[1],):
            raise ValueError("area must have one entry per column of vis")
        if not np.all(np.isfinite(self.area)) or np.any(self.area <= 0):
            raise ValueError("triangle areas must be positive")
        self.vis_csc = vis.tocsc()
        self.vis_csc.sort_indices()

    @property
    def m(self) -> int:
        return self.vis.shape[0]

    @property
    def n(self) -> int:
        return self.vis.shape[1]

    @property
    def nnz(self) -> int:
        return int(self.vis.nnz)

    def coverable(self) -> np.ndarray:
        """Boolean mask of triangles seen by at least one candidate."""
        return np.diff(self.vis_csc.indptr) > 0

    def coverable_area(self) -> float:
        return float(self.area[self.coverable()].sum())

    def target(self, tau: float) -> float:
        """Area that a feasible solution must cover."""
        if not 0 < tau <= 1:
            raise ValueError("tau must be in (0, 1]")
        area = self.coverable_area()
        if area == 0:
            raise ValueError("no coverable faces")
        return tau * area

    def row(self, v: int) -> np.ndarray:
        return self.vis.indices[self.vis.indptr[v]:self.vis.indptr[v + 1]]

    def col(self, f: int) -> np.ndarray:
        return self.vis_csc.indices[self.vis_csc.indptr[f]:self.vis_csc.indptr[f + 1]]

    def covered_mask(self, selected) -> np.ndarray:
        mask = np.zeros(self.n, dtype=bool)
        for v in selected:
            mask[self.row(v)] = True
        return mask

    def covered_area(self, selected) -> float:
        return float(self.area[self.covered_mask(selected)].sum())

    def is_feasible(self, selected, tau: float, rtol: float = 1e-9) -> bool:
        t = self.target(tau)
        if tau == 1.0:
            return bool(self.covered_mask(selected)[self.coverable()].all())
        return self.covered_area(selected) >= t - rtol * t
