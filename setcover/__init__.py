"""setcover/ (TV2): phase 1, choose the viewpoints with (partial) set cover.

Frozen signature (PLAN.md section 3):
    set_cover(Vis, areas, tau, method) -> list[int]

Vis is the (|F|, |V|) 0/1 matrix of geometry/; the result lists chosen candidates (columns of Vis).
tau is the required fraction of the *coverable* area, i.e. of the faces that at least one candidate
sees (faces no candidate sees cannot be covered by any choice; their share is a property of the
candidates of geometry/). The optional `counters` dict is filled with language-independent work
counts, like the other modules.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from .greedy import (GREEDY_VARIANTS, GreedyResult, greedy_incremental, greedy_lazy,
                     greedy_naive, prune_redundant)
from .ilp import ILPResult, lp_rounding, solve_ilp, solve_lp
from .instance import SetCoverInstance
from .reduction import vertex_cover_to_set_cover

METHODS = ("greedy", "lazy", "incremental", "ilp", "lp")


class ILPNotCertified(RuntimeError):
    """The ILP did not certify an optimum; result preserves status, incumbent and bound."""

    def __init__(self, result: ILPResult):
        self.result = result
        super().__init__(f"ILP did not certify an optimum (status {result.status})")


def set_cover(Vis, areas, tau, method, counters: dict | None = None, prune: bool = False,
              time_limit: float = 60.0) -> list[int]:
    """Choose candidates so that the seen area is at least tau of the coverable area.

    method: greedy (recompute every gain), lazy (heap, same result as greedy), incremental
    (gain updates by column, same result), ilp (exact, HiGHS), lp (LP relaxation, rounded).
    prune: drop redundant viewpoints afterwards (reverse delete); never makes the cover larger.
    The ILP method raises ILPNotCertified (a RuntimeError) if no certified optimum
    is returned. The supplied counters retain ilp_status and ilp_bound even on failure.
    The exception's result or solve_ilp exposes a timed incumbent without calling it optimal.
    Invalid tau, method or input dimensions raise ValueError.
    coverage_global uses all faces. covered_fraction_of_coverable uses visible faces.
    """
    if counters is None:
        counters = {}
    vis = sp.csr_matrix(Vis)
    if vis.shape[0] != len(areas):
        raise ValueError(f"Vis has {vis.shape[0]} rows (faces) but areas has {len(areas)} entries")
    inst = SetCoverInstance(vis.T.tocsr(), np.asarray(areas, dtype=float))
    inst.target(tau)  # validates tau

    variant = {"greedy": "naive", "lazy": "lazy", "incremental": "incremental"}.get(method)
    if variant is not None:
        res = GREEDY_VARIANTS[variant](inst, tau)
        selected = list(res.selected)
        counters.update(res.counters)
    elif method == "ilp":
        res = solve_ilp(inst, tau, time_limit=time_limit)
        counters.update(ilp_status=res.status, ilp_bound=res.bound)
        if res.status != "optimal" or not res.selected:
            raise ILPNotCertified(res)
        selected = list(res.selected)
    elif method == "lp":
        selected, bound = lp_rounding(inst, tau)
        counters.update(lp_bound=bound)
    else:
        raise ValueError(f"method must be one of {METHODS}, got {method!r}")

    if prune:
        selected, removed = prune_redundant(inst, selected, tau)
        counters["pruned"] = removed
    if not inst.is_feasible(selected, tau):
        raise RuntimeError("selected viewpoints fail the original area threshold")
    covered = inst.covered_area(selected)
    total = float(inst.area.sum())
    coverable = inst.coverable_area()
    counters.update(k=len(selected), coverable_fraction=coverable / total,
                    covered_fraction_of_coverable=covered / coverable,
                    coverage_global=covered / total, global_target_feasible=coverable >= tau * total,
                    global_target_met=covered >= tau * total)
    return selected


__all__ = ["set_cover", "METHODS", "SetCoverInstance", "GreedyResult", "greedy_naive",
           "greedy_incremental", "greedy_lazy", "prune_redundant", "GREEDY_VARIANTS", "ILPResult",
           "solve_ilp", "solve_lp", "lp_rounding", "vertex_cover_to_set_cover", "ILPNotCertified"]
