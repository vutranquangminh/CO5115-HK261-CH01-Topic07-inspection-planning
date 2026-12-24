"""Metrics of a finished plan that the assignment lists for coverage path planning (REQUIREMENTS.md, 3.1)."""
from __future__ import annotations

import numpy as np


def overlap_fraction(vis, areas: np.ndarray, selected) -> float:
    """Area share of the seen surface that two or more selected viewpoints see."""
    if len(selected) == 0:
        return 0.0
    hits = np.asarray(vis[:, list(selected)].sum(axis=1)).ravel()
    seen = float(areas[hits > 0].sum())
    return float(areas[hits > 1].sum()) / seen if seen else 0.0


def flight_metrics(legs: list, yaws, *, speed_mps: float, yaw_rate_rps: float, turn_deg: float = 45.0) -> dict:
    """Turns and flight time of a closed tour.

    ``legs[i]`` is the (m, 3) path from tour stop i to stop i + 1 and ``yaws[i]`` the camera yaw at stop i, in
    radians. A leg takes as long as the slower of translating and yawing, the model of Bircher et al. Acceleration
    and hover time are ignored, so the time is a lower bound.

    ``n_turns`` counts path vertices where the heading changes by more than ``turn_deg``; ``turn_angle_deg`` sums
    every heading change and needs no threshold.
    """
    yaws = np.asarray(yaws, dtype=float)
    lengths = np.array([np.linalg.norm(np.diff(leg, axis=0), axis=1).sum() for leg in legs])
    turned = np.abs((np.roll(yaws, -1) - yaws + np.pi) % (2 * np.pi) - np.pi)
    time = np.maximum(lengths / speed_mps, turned / yaw_rate_rps).sum()

    path = np.concatenate(legs) if legs else np.empty((0, 3))
    steps = np.roll(path, -1, axis=0) - path
    norms = np.linalg.norm(steps, axis=1)
    heading = steps[norms > 1e-9] / norms[norms > 1e-9, None]
    cosine = np.clip((heading * np.roll(heading, 1, axis=0)).sum(axis=1), -1.0, 1.0)
    angles = np.degrees(np.arccos(cosine))
    return {"flown_length": float(lengths.sum()), "n_turns": int((angles > turn_deg).sum()),
            "turn_angle_deg": float(angles.sum()), "flight_time_s": float(time)}
