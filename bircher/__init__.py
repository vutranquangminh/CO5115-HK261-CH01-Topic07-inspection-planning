"""bircher/ (TV3): a sampling variant of the viewpoint resampling loop of Bircher et al. (2016).

Idea: every triangle f keeps exactly one viewpoint v_f that sees it. Repeat:
    1. D <- flight cost between the viewpoints         (routing/, TV4)
    2. T <- tour over D                                 (tsp/, LKH-3 by default)
    3. for each f in tour order, pick a new v_f among candidates that SEE f, minimising
       d(prev, v_f) + d(v_f, next)
until the tour length improves by less than `tol` or `n_iter` rounds have run.

Difference from the paper: in step 3 the paper solves a constrained optimisation for each
viewpoint inside the region where it sees f (sensor and incidence constraints); this code
draws `n_samples` valid viewpoints and keeps the best one, the current viewpoint included, so
the local cost never gets worse. It is therefore not an exact reproduction.

`bircher_plan` takes the stages as functions (sample_fn, cost_fn), so it runs on fixtures;
`bircher.bigben` wires it to geometry/, routing/ and LKH on BigBen, the paper's mesh.
"""
from .loop import bircher_plan

__all__ = ["bircher_plan"]
