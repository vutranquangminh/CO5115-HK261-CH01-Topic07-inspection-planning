"""Camera frustum model and orientation conversions (yaw/pitch in radians).

Conventions (resolving docs/03-pipeline-and-data.md section 5):
  - Position ``(x, y, z)`` is in world metres (right-handed, +Z up).
  - ``yaw`` in ``[-pi, pi]`` is azimuth in the XY plane from +X toward +Y.
  - ``pitch`` in ``[-pi/2, pi/2]`` is elevation from the XY plane toward +Z.
  - Optical axis: ``d = (cos(pitch)*cos(yaw), cos(pitch)*sin(yaw), sin(pitch))``.
  - Zero-roll camera basis: ``right = normalize(d x e_z)``, ``up = right x d``
    (with ``e_y`` fallback at the +/-Z poles).
  - Rectangular frustum by default (``fov_h_deg=90``, ``fov_v_deg=60``), or symmetric
    cone when ``fov_deg`` is given without horizontal/vertical FOVs.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Mapping

import numpy as np


@dataclass(frozen=True)
class Camera:
    """Pinhole sensor frustum and inspection quality limits."""

    fov_h_deg: float = 90.0
    fov_v_deg: float = 60.0
    d_min: float = 1.0
    d_max: float = 10.0
    theta_deg: float = 60.0
    fov_deg: float | None = None  # when set, uses a symmetric cone of full angle fov_deg

    def __post_init__(self) -> None:
        if self.d_min < 0 or self.d_max <= self.d_min:
            raise ValueError(f"invalid depth range [{self.d_min}, {self.d_max}]")
        if not (0.0 < self.theta_deg <= 90.0):
            raise ValueError(f"theta_deg must be in (0, 90], got {self.theta_deg}")
        if self.fov_deg is not None:
            if not (0.0 < self.fov_deg < 180.0):
                raise ValueError(f"fov_deg must be in (0, 180), got {self.fov_deg}")
        else:
            if not (0.0 < self.fov_h_deg < 180.0 and 0.0 < self.fov_v_deg < 180.0):
                raise ValueError("fov_h_deg and fov_v_deg must be in (0, 180)")

    @classmethod
    def from_spec(cls, cam: "Camera | Mapping[str, Any] | None") -> "Camera":
        """Build a Camera from a Camera instance, a config dict, or None (defaults)."""
        if cam is None:
            return cls()
        if isinstance(cam, cls):
            return cam
        if isinstance(cam, Mapping):
            d_max = float(cam.get("d_max", 10.0))
            d_min = float(cam.get("d_min", min(1.0, 0.25 * d_max)))
            theta = float(cam.get("theta_deg", cam.get("max_incidence_deg", 60.0)))
            if "fov_deg" in cam and "fov_h_deg" not in cam and "fov_v_deg" not in cam:
                fov = float(cam["fov_deg"])
                return cls(
                    fov_h_deg=fov,
                    fov_v_deg=fov,
                    d_min=d_min,
                    d_max=d_max,
                    theta_deg=theta,
                    fov_deg=fov,
                )
            return cls(
                fov_h_deg=float(cam.get("fov_h_deg", 90.0)),
                fov_v_deg=float(cam.get("fov_v_deg", 60.0)),
                d_min=d_min,
                d_max=d_max,
                theta_deg=theta,
                fov_deg=None,
            )
        # Object with attributes
        return cls(
            fov_h_deg=float(getattr(cam, "fov_h_deg", 90.0)),
            fov_v_deg=float(getattr(cam, "fov_v_deg", 60.0)),
            d_min=float(getattr(cam, "d_min", 1.0)),
            d_max=float(getattr(cam, "d_max", 10.0)),
            theta_deg=float(getattr(cam, "theta_deg", 60.0)),
            fov_deg=getattr(cam, "fov_deg", None),
        )

    @property
    def tan_half_h(self) -> float:
        return math.tan(math.radians(0.5 * self.fov_h_deg))

    @property
    def tan_half_v(self) -> float:
        return math.tan(math.radians(0.5 * self.fov_v_deg))

    @property
    def cos_half_cone(self) -> float:
        angle = self.fov_deg if self.fov_deg is not None else max(self.fov_h_deg, self.fov_v_deg)
        return math.cos(math.radians(0.5 * angle))

    @property
    def cos_theta(self) -> float:
        return math.cos(math.radians(self.theta_deg))


def yaw_pitch_to_direction(yaw: np.ndarray | float, pitch: np.ndarray | float) -> np.ndarray:
    """Convert yaw, pitch (radians) to unit forward vectors, shape (..., 3)."""
    yaw_a = np.asarray(yaw, dtype=np.float64)
    pitch_a = np.asarray(pitch, dtype=np.float64)
    cp = np.cos(pitch_a)
    return np.stack([cp * np.cos(yaw_a), cp * np.sin(yaw_a), np.sin(pitch_a)], axis=-1)


def direction_to_yaw_pitch(direction: np.ndarray) -> np.ndarray:
    """Convert non-zero 3D direction vectors (..., 3) to (..., 2) [yaw, pitch] in radians."""
    d = np.asarray(direction, dtype=np.float64)
    norm = np.linalg.norm(d, axis=-1, keepdims=True)
    if np.any(norm <= 1e-15):
        raise ValueError("cannot compute yaw/pitch of a zero vector")
    u = d / norm
    yaw = np.arctan2(u[..., 1], u[..., 0])
    pitch = np.arcsin(np.clip(u[..., 2], -1.0, 1.0))
    return np.stack([yaw, pitch], axis=-1)


def camera_basis(yaw: np.ndarray, pitch: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return orthonormal (forward, right, up) arrays of shape (V, 3) for V viewpoints."""
    forward = yaw_pitch_to_direction(yaw, pitch)  # (V, 3)
    world_up = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    right = np.cross(forward, world_up[None, :])
    r_norm = np.linalg.norm(right, axis=1, keepdims=True)

    # Fallback when looking straight up/down along +/-Z
    pole = (r_norm[:, 0] < 1e-8)
    if np.any(pole):
        fallback_ref = np.array([0.0, 1.0, 0.0], dtype=np.float64)
        right[pole] = np.cross(forward[pole], fallback_ref[None, :])
        r_norm = np.linalg.norm(right, axis=1, keepdims=True)

    right = right / r_norm
    up = np.cross(right, forward)
    return forward, right, up
