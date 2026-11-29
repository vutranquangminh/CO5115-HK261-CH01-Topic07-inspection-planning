"""Distance-aware greedy: weighted set cover whose cost includes the flight detour.

Plain greedy set cover (Chvatal 1979) ignores where viewpoints are. Here the cost of a viewpoint
is 1 + lam * insertion_cost / dbar, where insertion_cost is the extra tour length of inserting it
at its cheapest place in the current tour. lam = 0 gives the classic greedy selection.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from .tour import _add, two_opt


def distance_aware_greedy(
    Vis,
    areas: np.ndarray,
    tau: float,
    D: np.ndarray,
    lam: float = 1.0,
    start: int | None = None,
    polish: bool = True,
    counters: dict | None = None,
) -> list[int]:
    """Choose viewpoints and their tour together; returns the plan in visiting order.

    Each pick maximises gain / (1 + lam * delta / dbar) (ties: lowest index), where gain is the
    still-uncovered area a candidate sees and delta its cheapest insertion cost into the tour.
    `start` is put in the tour first and its coverage counts. Raises ValueError when the
    coverage target cannot be reached.

    Time O(nnz(Vis) + |V| * |S|^2) (gain updates touch each nonzero once; insertion costs are
    recomputed each pick over the |S| tour edges), memory O(|V| * |S| + |F|) extra plus a CSC copy of Vis.
    Lazy evaluation (heap) is NOT valid here: insertion costs can decrease as the tour grows, so
    scores are not monotonically non-increasing.
    Counters: iterations, gain_updates, insertion_evals (+ two_opt counters when polishing).
    """
    if not 0 < tau <= 1:
        raise ValueError("tau must be in (0, 1]")
    Vis = sp.csr_matrix(Vis)
    Vc = sp.csc_matrix(Vis, copy=True)
    Vc.eliminate_zeros()
    n_f, n = Vis.shape
    total = float(areas.sum())
    target = tau * total - 1e-9 * total
    eps = 1e-12 * total  # gains below this are float residue, i.e. zero
    off = n * (n - 1)
    dbar = (D.sum() - np.trace(D)) / off if off else 0.0
    if dbar <= 0:
        dbar = 1.0

    gain = np.asarray(Vis.T @ areas, dtype=float).ravel()
    covered = np.zeros(n_f, dtype=bool)
    chosen = np.zeros(n, dtype=bool)
    covered_area = 0.0
    T: list[int] = []
    picks = gain_updates = insertion_evals = 0

    def take(v: int, pos: int) -> None:
        nonlocal covered_area, gain_updates
        faces = Vc.indices[Vc.indptr[v] : Vc.indptr[v + 1]]
        new = faces[~covered[faces]]
        covered[new] = True
        covered_area += float(areas[new].sum())
        sub = Vis[new]
        gain[:] -= np.asarray(sub.T @ areas[new]).ravel()
        gain_updates += sub.nnz
        chosen[v] = True
        T.insert(pos, v)

    if start is not None:
        take(int(start), 0)
    while covered_area < target:
        k = len(T)
        if k == 0:
            delta = np.zeros(n)
        elif k == 1:
            delta = 2 * D[T[0]]
        else:
            ta = np.array(T)
            tb = np.roll(ta, -1)
            cost = D[ta] + D[tb] - D[ta, tb][:, None]
            delta = cost.min(axis=0)
            where = cost.argmin(axis=0)
        insertion_evals += k * n
        usable = (~chosen) & (gain > eps)
        if not usable.any():
            raise ValueError("coverage target unreachable: no candidate adds uncovered area")
        score = np.where(usable, gain / (1 + lam * delta / dbar), -np.inf)
        v = int(np.argmax(score))
        take(v, k if k < 2 else int(where[v]) + 1)
        picks += 1

    _add(counters, "iterations", picks)
    _add(counters, "gain_updates", gain_updates)
    _add(counters, "insertion_evals", insertion_evals)
    return two_opt(D, T, counters) if polish else T
