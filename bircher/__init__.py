"""bircher/ (TV3): reproduction of the viewpoint resampling loop of Bircher et al. (2016).

Idea: every triangle f keeps exactly one viewpoint v_f that sees it. Repeat:
    1. D <- flight cost between the viewpoints         (routing/, TV4)
    2. T <- tour over D                                 (tsp/, LKH-3 by default)
    3. for each f in tour order, pick a new v_f among candidates that SEE f, minimising
       d(prev, v_f) + d(v_f, next)                       (the paper solves a constrained
       optimisation; this version samples candidates and keeps the best, see the report)
until the tour length improves by less than `tol` or `n_iter` rounds have run.

This package does not import geometry/ or routing/: those stages are passed in as functions, so
it runs on fixtures before the real TV1 / TV4 code exists.
"""
from .loop import bircher_plan

__all__ = ["bircher_plan"]
