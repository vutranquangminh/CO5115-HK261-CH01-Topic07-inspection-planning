"""ILP model and LP relaxation of partial set cover (solved with HiGHS via SciPy).

Variables: x_v in {0,1} (viewpoint v selected), y_f in {0,1} (triangle f counted
as covered), for coverable triangles only.

    min   sum_v x_v
    s.t.  y_f - sum_{v : Vis[v,f]=1} x_v <= 0      for every coverable f
          sum_f a_f y_f >= tau * A_cov
          0 <= x, y <= 1,  x, y integer (ILP)  /  continuous (LP)

For tau = 1 the y variables are fixed to 1 and the model is the classical
set cover ILP:  min sum x_v  s.t.  sum_{v sees f} x_v >= 1.
"""
from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, milp

from .instance import SetCoverInstance


@dataclass
class ILPResult:
    status: str            # "optimal", "time_limit", "infeasible", ...
    objective: float       # number of viewpoints (ILP) or LP value
    bound: float           # proven lower bound (dual bound for ILP, = objective for LP)
    selected: list[int]
    runtime_s: float
    relaxed: bool


def _build(inst: SetCoverInstance, tau: float):
    inst.target(tau)
    cov = np.flatnonzero(inst.coverable())
    m, nc = inst.m, len(cov)
    a = inst.area[cov]
    vis_c = inst.vis_csc[:, cov]                          # m x nc
    if tau >= 1.0:
        c = np.ones(m)
        cons = [LinearConstraint(vis_c.T.tocsr().astype(float), lb=1.0, ub=np.inf)]
        return c, cons, m, cov
    c = np.concatenate([np.ones(m), np.zeros(nc)])
    link = sp.hstack([-vis_c.T.astype(float), sp.identity(nc, format="csr")]).tocsr()
    area_row = sp.csr_matrix(np.concatenate([np.zeros(m), a])[None, :])
    target = tau * a.sum()
    cons = [LinearConstraint(link, lb=-np.inf, ub=0.0),
            LinearConstraint(area_row, lb=target * (1 - 1e-12), ub=np.inf)]
    return c, cons, m + nc, cov


def solve(inst: SetCoverInstance, tau: float = 1.0, relax: bool = False,
          time_limit: float = 60.0) -> ILPResult:
    t0 = time.perf_counter()
    c, cons, nvar, _ = _build(inst, tau)
    integrality = np.zeros(nvar) if relax else np.ones(nvar)
    res = milp(c, constraints=cons, integrality=integrality, bounds=Bounds(0, 1),
               options={"time_limit": time_limit, "disp": False, "mip_rel_gap": 0.0})
    runtime = time.perf_counter() - t0
    status = {0: "optimal", 1: "time_limit", 2: "infeasible"}.get(res.status, f"status{res.status}")
    # An incumbent is an upper bound. Missing dual information cannot certify it.
    dual = getattr(res, "mip_dual_bound", None)
    bound = float(dual) if dual is not None and not relax else float("nan")
    if res.x is None:
        return ILPResult(status, float("nan"), bound, [], runtime, relax)
    obj = float(res.fun)
    if status == "optimal":
        bound = obj
    if relax:
        return ILPResult(status, obj, bound, [], runtime, True)
    sel = [int(v) for v in np.flatnonzero(res.x[: inst.m] > 0.5)]
    if not inst.is_feasible(sel, tau):
        raise RuntimeError("ILP solution fails the original area threshold")
    return ILPResult(status, float(len(sel)), bound, sel, runtime, False)


def solve_ilp(inst, tau=1.0, time_limit=60.0) -> ILPResult:
    return solve(inst, tau, relax=False, time_limit=time_limit)


def solve_lp(inst, tau=1.0, time_limit=60.0) -> ILPResult:
    return solve(inst, tau, relax=True, time_limit=time_limit)


def lp_rounding(inst: SetCoverInstance, tau: float = 1.0):
    """Feasible cover from the LP relaxation: take viewpoints in decreasing order of x_v
    (ties: smallest index) until the target is met, then drop redundant ones.

    Returns (selected, lp_value). No approximation guarantee is claimed for this rounding;
    lp_value is a lower bound on OPT.
    """
    from .greedy import prune_redundant

    c, cons, nvar, _ = _build(inst, tau)
    res = milp(c, constraints=cons, integrality=np.zeros(nvar), bounds=Bounds(0, 1),
               options={"disp": False})
    if res.status != 0 or res.x is None:
        raise RuntimeError(f"LP relaxation failed (status {res.status})")
    x = res.x[: inst.m]
    order = sorted(range(inst.m), key=lambda v: (-x[v], v))
    target = inst.target(tau)
    coverable = inst.coverable()
    covered = np.zeros(inst.n, dtype=bool)
    selected = []
    for v in order:
        if (covered[coverable].all() if tau == 1.0 else
                float(inst.area[covered].sum()) >= target):
            break
        row = inst.row(v)
        new = row[~covered[row]]
        if len(new) == 0:
            continue
        covered[new] = True
        selected.append(v)
    selected, _ = prune_redundant(inst, selected, tau)
    return selected, float(res.fun)
