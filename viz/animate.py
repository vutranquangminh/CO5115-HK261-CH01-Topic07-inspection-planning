"""TV5 visualisation: side-by-side 3D animation and static figure of inspection plans.

Each plan is drawn in its own 3D subplot (same axis limits) as a UAV flying its closed tour around the mesh.
Faces turn from light gray (not yet seen) to green (covered); faces seen by the most recent photo are orange.
All plans fly at the same speed, so a shorter tour finishes earlier and holds its final state.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import animation  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: E402

_UNSEEN = (0.85, 0.85, 0.85, 1.0)
_COVERED = (0.35, 0.75, 0.40, 1.0)
_RECENT = (1.0, 0.55, 0.0, 1.0)
_PALETTE = np.array([_UNSEEN, _COVERED, _RECENT])
_COLORS = ["tab:blue", "tab:purple", "tab:red", "tab:brown"]


def _default_leg(cands):
    return lambda u, v: np.vstack([cands[u, :3], cands[v, :3]])


def _prepare(mesh, cands, Vis, plans, leg):
    """Per plan: flight polyline, cumulative arc length, arrival arc length per viewpoint, first-seen index per face.

    Time O(sum of path points + nnz of the plan's Vis columns), memory O(path points + |F|) per plan.
    """
    if not 1 <= len(plans) <= 4:
        raise ValueError("plans must hold 1 to 4 entries")
    cands = np.asarray(cands, dtype=float)
    if leg is None:
        leg = _default_leg(cands)
    csc = Vis.tocsc()
    n_faces = Vis.shape[0]
    out = []
    for p in plans:
        order = [int(v) for v in p["order"]]
        if not order:
            raise ValueError(f"plan {p['name']!r} is empty")
        pieces = [cands[order[0], :3][None, :]]
        arrival = [0.0]
        total = 0.0
        for a, b in zip(order, order[1:] + order[:1]):
            seg = np.asarray(leg(a, b), dtype=float)
            total += float(np.linalg.norm(np.diff(seg, axis=0), axis=1).sum())
            pieces.append(seg[1:])
            if len(arrival) < len(order):
                arrival.append(total)
        path = np.vstack(pieces)
        cum = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))])
        first = np.full(n_faces, len(order), dtype=int)
        for i, v in enumerate(order):
            rows = csc.indices[csc.indptr[v]:csc.indptr[v + 1]]
            first[rows] = np.minimum(first[rows], i)
        out.append({"name": p["name"], "order": order, "path": path, "cum": cum,
                    "arrival": np.array(arrival), "first": first, "length": float(cum[-1]),
                    "csc": csc})
    return out


def _build_figure(mesh, cands, prep, title):
    """Create the figure, one 3D axes per plan, and the artists that are updated per frame."""
    n = len(prep)
    verts = np.asarray(mesh.vertices, dtype=float)
    pts = np.vstack([verts] + [cands[p["order"], :3] for p in prep])
    lo, hi = pts.min(axis=0), pts.max(axis=0)
    span = np.maximum(hi - lo, 1e-6)
    pad = 0.05 * span
    tri = verts[np.asarray(mesh.faces, dtype=int)]
    fig = plt.figure(figsize=(6 * n, 6))
    if title:
        fig.suptitle(title, fontsize=20)
    arrow = 0.12 * span.max()
    arts = []
    for i, p in enumerate(prep):
        ax = fig.add_subplot(1, n, i + 1, projection="3d")
        ax.set_xlim(lo[0] - pad[0], hi[0] + pad[0])
        ax.set_ylim(lo[1] - pad[1], hi[1] + pad[1])
        ax.set_zlim(lo[2] - pad[2], hi[2] + pad[2])
        ax.set_box_aspect(tuple(span + 2 * pad))
        ax.view_init(elev=25, azim=-60)
        ax.set_xlabel("x (m)", fontsize=11)
        ax.set_ylabel("y (m)", fontsize=11)
        ax.set_zlabel("z (m)", fontsize=11)
        ax.tick_params(labelsize=9)
        poly = Poly3DCollection(tri, facecolors=_PALETTE[0], edgecolors=(0.3, 0.3, 0.3, 0.6), linewidths=0.3)
        ax.add_collection3d(poly)
        c = _COLORS[i % len(_COLORS)]
        vp = cands[p["order"], :3]
        (todo,) = ax.plot(vp[:, 0], vp[:, 1], vp[:, 2], "o", mfc="none", mec=c, ms=6)
        (done,) = ax.plot([], [], [], "o", color=c, ms=6)
        (line,) = ax.plot([], [], [], "-", color=c, lw=1.5)
        (uav,) = ax.plot([], [], [], "o", color="red", mec="black", ms=11)
        text = ax.text2D(0.02, 0.97, "", transform=ax.transAxes, fontsize=13, va="top")
        arts.append({"ax": ax, "poly": poly, "todo": todo, "done": done, "line": line, "uav": uav,
                     "text": text, "quiver": None, "arrow": arrow})
    fig.subplots_adjust(left=0.0, right=0.96, bottom=0.0, top=0.92 if title else 1.0, wspace=0.05)
    return fig, arts


def _draw_state(p, a, cands, areas, total_area, s):
    """Set every artist of one plan to the state after flying arc length s. O(|F| + path points)."""
    k = int(np.searchsorted(p["arrival"], s + 1e-9, side="right"))
    k = max(k, 1)
    state = (p["first"] < k).astype(int)
    last = p["order"][k - 1]
    csc = p["csc"]
    state[csc.indices[csc.indptr[last]:csc.indptr[last + 1]]] = 2
    a["poly"].set_facecolor(_PALETTE[state])
    covered = areas[p["first"] < k].sum() / total_area if total_area > 0 else 0.0
    path, cum = p["path"], p["cum"]
    idx = int(np.searchsorted(cum, s, side="right"))
    pos = np.array([np.interp(s, cum, path[:, d]) for d in range(3)])
    flown = np.vstack([path[:idx], pos])
    a["line"].set_data_3d(flown[:, 0], flown[:, 1], flown[:, 2])
    a["uav"].set_data_3d([pos[0]], [pos[1]], [pos[2]])
    vp = cands[p["order"][:k], :3]
    a["done"].set_data_3d(vp[:, 0], vp[:, 1], vp[:, 2])
    if a["quiver"] is not None:
        a["quiver"].remove()
    x, y, z, yaw, pitch = cands[last, :5]
    d = np.array([np.cos(pitch) * np.cos(yaw), np.cos(pitch) * np.sin(yaw), np.sin(pitch)])
    a["quiver"] = a["ax"].quiver(x, y, z, *d, length=a["arrow"], color="black", linewidth=2)
    a["text"].set_text(f"{p['name']}\ncoverage {100 * covered:.1f}%\nflown {min(s, p['length']):.1f} m\n"
                       f"photos {k}/{len(p['order'])}")


def _check_out(out, exts):
    out = Path(out)
    if out.suffix.lower() not in exts:
        raise ValueError(f"unsupported extension {out.suffix!r}, expected one of {exts}")
    out.parent.mkdir(parents=True, exist_ok=True)
    return out


def plot_plans(mesh, cands, Vis, plans, out, leg=None, title=None) -> None:
    """Save the final state of every plan (all photos taken, full path drawn) as one PNG (dpi 150).

    Time O(sum of path points + nnz of the plans' Vis columns + |F|) per plan; memory O(|F| + path points).
    Relies on a CSC copy of Vis and a Poly3DCollection of the mesh faces.
    """
    out = _check_out(out, (".png",))
    cands = np.asarray(cands, dtype=float)
    prep = _prepare(mesh, cands, Vis, plans, leg)
    fig, arts = _build_figure(mesh, cands, prep, title)
    areas = np.asarray(mesh.areas, dtype=float)
    for p, a in zip(prep, arts):
        _draw_state(p, a, cands, areas, areas.sum(), p["length"])
    fig.savefig(out, dpi=150)
    plt.close(fig)


def animate_plans(mesh, cands, Vis, plans, out, leg=None, fps=15, seconds=12.0, title=None) -> int:
    """Render the plans flying at equal speed to a .gif (Pillow) or .mp4 (ffmpeg); return the frame count.

    frames = max(2, round(fps * seconds)). Per frame O(|F| + path points) per plan (face colours are updated in
    place with set_facecolor, the collection is never rebuilt); memory O(|F| + path points) per plan.
    Raises ValueError for another extension and RuntimeError when .mp4 is asked but ffmpeg is missing.
    """
    out = _check_out(out, (".gif", ".mp4"))
    if out.suffix.lower() == ".mp4":
        if not animation.FFMpegWriter.isAvailable():
            raise RuntimeError("writing .mp4 needs ffmpeg, which was not found on PATH; install it or use .gif")
        writer = animation.FFMpegWriter(fps=fps)
    else:
        writer = animation.PillowWriter(fps=fps)
    cands = np.asarray(cands, dtype=float)
    prep = _prepare(mesh, cands, Vis, plans, leg)
    fig, arts = _build_figure(mesh, cands, prep, title)
    areas = np.asarray(mesh.areas, dtype=float)
    total_area = areas.sum()
    frames = max(2, round(fps * seconds))
    speed = max(p["length"] for p in prep) / (frames - 1)
    with writer.saving(fig, str(out), dpi=80):
        for t in range(frames):
            for p, a in zip(prep, arts):
                _draw_state(p, a, cands, areas, total_area, min(t * speed, p["length"]))
            writer.grab_frame()
    plt.close(fig)
    return frames
