"""Shared cache helpers for ``data/cache/Vis_<mesh>_<seed>.npz`` (PLAN.md section 3).

Archive layout (resolving docs/03-pipeline-and-data.md section 5):
  - Standard SciPy CSR arrays ``data``, ``indices``, ``indptr``, ``shape``, ``format``
    so ``scipy.sparse.load_npz(path)`` loads ``Vis`` directly with zero custom code.
  - Optional companion arrays ``cands`` ((|V|, 5) float64), ``areas`` ((|F|,) float64),
    and ``meta_json`` (UTF-8 JSON string) when loaded via ``load_visibility_cache``.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import scipy.sparse as sp


def visibility_cache_path(mesh_name: str, seed: int, cache_dir: str | Path = "data/cache") -> Path:
    return Path(cache_dir) / f"Vis_{mesh_name}_{seed}.npz"


def save_visibility_cache(
    mesh_name: str,
    seed: int,
    vis: sp.spmatrix,
    *,
    cands: np.ndarray | None = None,
    areas: np.ndarray | None = None,
    meta: dict[str, Any] | None = None,
    cache_dir: str | Path = "data/cache",
) -> Path:
    """Write ``Vis_<mesh>_<seed>.npz`` compatible with ``scipy.sparse.load_npz``."""
    csr = sp.csr_matrix(vis)
    out = visibility_cache_path(mesh_name, seed, cache_dir)
    out.parent.mkdir(parents=True, exist_ok=True)

    arrays: dict[str, Any] = {
        "indices": csr.indices,
        "indptr": csr.indptr,
        "format": np.array(csr.format.encode("ascii")),
        "shape": np.array(csr.shape, dtype=np.int64),
        "data": csr.data,
    }
    if cands is not None:
        arrays["cands"] = np.asarray(cands, dtype=np.float64)
    if areas is not None:
        arrays["areas"] = np.asarray(areas, dtype=np.float64)
    if meta is not None:
        arrays["meta_json"] = np.array(json.dumps(meta))

    np.savez_compressed(out, **arrays)
    return out


def load_visibility_cache(
    mesh_name: str,
    seed: int,
    cache_dir: str | Path = "data/cache",
) -> dict[str, Any]:
    """Load ``Vis_<mesh>_<seed>.npz`` and return ``{"vis": csr, "cands": ..., "areas": ..., "meta": ...}``."""
    path = visibility_cache_path(mesh_name, seed, cache_dir)
    vis = sp.load_npz(path)
    out: dict[str, Any] = {"vis": vis, "path": path, "cands": None, "areas": None, "meta": {}}
    with np.load(path, allow_pickle=False) as npz:
        if "cands" in npz:
            out["cands"] = np.array(npz["cands"], dtype=np.float64)
        if "areas" in npz:
            out["areas"] = np.array(npz["areas"], dtype=np.float64)
        if "meta_json" in npz:
            out["meta"] = json.loads(str(npz["meta_json"].item()))
    return out
