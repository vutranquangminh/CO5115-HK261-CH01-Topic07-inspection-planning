"""TV5 local web viewer: one HTML page (data inlined) that replays the plans in an interactive 3D view.

`python -m viz` writes it to results/tv5/viz/index.html; `make serve` serves results/tv5 at http://localhost:8000/viz/.
Self-contained: plain canvas 2D rendering, no external scripts, works offline.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .animate import _prepare

_TEMPLATE = Path(__file__).with_name("web.html")


def _r(a):
    return np.round(np.asarray(a, dtype=float), 3).tolist()


def scene_data(name, title, mesh, cands, Vis, plans, leg=None, tau=None, labels=None) -> dict:
    """JSON-ready dict of one scene: the mesh and, per plan, flight path, arrival distances, first photo seeing each face.

    Time O(sum of path points + nnz of the plans' Vis columns + |F|) per plan (one _prepare call); memory the same.
    """
    cands = np.asarray(cands, dtype=float)
    prep = _prepare(mesh, cands, Vis, plans, leg)
    csc = prep[0]["csc"]
    out = []
    for p in prep:
        o = p["order"]
        yaw, pitch = cands[o, 3], cands[o, 4]
        dirs = np.column_stack([np.cos(pitch) * np.cos(yaw), np.cos(pitch) * np.sin(yaw), np.sin(pitch)])
        out.append({"name": p["name"], "order": o, "length": round(p["length"], 3),
                    "viewpoints": _r(cands[o, :3]), "dirs": _r(dirs),
                    "labels": [labels[v] if labels else f"#{v}" for v in o],
                    "path": _r(p["path"]), "cum": _r(p["cum"]), "arrival": _r(p["arrival"]),
                    "first": p["first"].tolist(),
                    "seen": [csc.indices[csc.indptr[v]:csc.indptr[v + 1]].tolist() for v in o]})
    return {"name": name, "title": title, "tau": tau, "vertices": _r(mesh.vertices),
            "faces": np.asarray(mesh.faces, dtype=int).tolist(),
            "areas": np.asarray(mesh.areas, dtype=float).tolist(), "plans": out}


def write_site(scenes, out, figures=(), summary=None) -> Path:
    """Write the viewer page to `out`; figures are {"src", "caption"} with src relative to the page's folder."""
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    data = json.dumps({"scenes": scenes, "figures": list(figures), "summary": summary}, separators=(",", ":"))
    out.write_text(_TEMPLATE.read_text(encoding="utf-8").replace("__DATA__", data.replace("</", "<\\/")),
                   encoding="utf-8")
    return out
