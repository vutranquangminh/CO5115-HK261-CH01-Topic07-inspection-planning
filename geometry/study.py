"""Reproducible empirical study for TV1 geometry/ (REQUIREMENTS.md section 3, points 3-5).

Experiments:
  1. ``scaling``: BVH vs brute-force ray casting across mesh face counts |F| and candidate
     counts |V|, fitting log-log slopes on both wall-clock time (without tracemalloc) and
     language-independent counters, plus separate peak-memory measurement.
  2. ``profiling``: phase runtime breakdown, 4-check filter funnel, and cProfile function
     shares on the 2,499-face Marina Bay Sands benchmark mesh.
  3. ``ablation``: 30-seed comparison of candidate sampling strategies (``normal``,
     ``uniform``, ``hybrid``) and candidate budget ``|V|`` across synthetic and real
     benchmark meshes, with median [Q1; Q3] and paired Wilcoxon signed-rank + Holm tests.
  4. ``simplification``: 6-level QEM decimation study on two real benchmark structures
     (``BigBen.stl`` from Bircher et al. 2016 and ``mbs_3k.stl`` from FC-Planner 2024).
  5. ``density``: coverable area and set-cover size against candidates per square metre, on the
     benchmark meshes of ``configs/pipeline.yaml``; picks the density at which more candidates stop helping.
  6. ``export-cache``: write the shared ``data/cache/Vis_<mesh>_<seed>.npz`` of ``configs/pipeline.yaml``,
     built by the same ``experiments.runner.prepare_instance`` call the pipeline runner makes.
"""
from __future__ import annotations

import argparse
import cProfile
import csv
import json
import platform
import pstats
import time
import tracemalloc
from pathlib import Path
from typing import Any

import numpy as np
import scipy
import scipy.sparse as sp
from scipy.stats import wilcoxon

from .bvh import BVH
from .camera import Camera
from .candidates import candidate_count, generate_candidates
from .mesh import Mesh, _make_cylinder, load_mesh, simplify_mesh
from .visibility import visibility_matrix


# ---------------------------------------------------------------------------
# Statistics and log-log regression helpers
# ---------------------------------------------------------------------------

def fit_loglog(x: np.ndarray, y: np.ndarray) -> dict[str, float]:
    """Ordinary least-squares fit of log10(y) = intercept + slope * log10(x)."""
    lx = np.log10(np.asarray(x, dtype=np.float64))
    ly = np.log10(np.asarray(y, dtype=np.float64))
    slope, intercept = np.polyfit(lx, ly, 1)
    pred = intercept + slope * lx
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - ly.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-15 else 1.0
    return {"slope": float(slope), "intercept": float(intercept), "r2": float(r2)}


def holm_adjust(p_values: list[float] | np.ndarray) -> list[float]:
    """Holm-Bonferroni step-down adjusted p-values preserving input order."""
    p = np.asarray(p_values, dtype=np.float64)
    m = len(p)
    if m == 0:
        return []
    order = np.argsort(p)
    adjusted_sorted = np.empty(m, dtype=np.float64)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, float(p[idx]) * (m - rank))
        running_max = max(running_max, val)
        adjusted_sorted[rank] = running_max
    out = np.empty(m, dtype=np.float64)
    out[order] = adjusted_sorted
    return out.tolist()


def paired_wilcoxon_summary(a: np.ndarray, b: np.ndarray) -> dict[str, float]:
    """Two-sided paired Wilcoxon signed-rank test on equal-length seed-paired arrays."""
    diff = np.asarray(a, dtype=np.float64) - np.asarray(b, dtype=np.float64)
    med_diff = float(np.median(diff))
    if np.allclose(diff, 0.0):
        return {"median_diff": 0.0, "stat": 0.0, "p_raw": 1.0}
    res = wilcoxon(diff, zero_method="wilcox", alternative="two-sided")
    return {"median_diff": med_diff, "stat": float(res.statistic), "p_raw": float(res.pvalue)}


def median_iqr(values: list[float] | np.ndarray) -> dict[str, float]:
    arr = np.asarray(values, dtype=np.float64)
    q25, q50, q75 = np.percentile(arr, [25.0, 50.0, 75.0])
    return {"median": float(q50), "q1": float(q25), "q3": float(q75), "iqr": float(q75 - q25)}


def _greedy_cover_count(vis: sp.csr_matrix, areas: np.ndarray, tau_cov: float = 0.95) -> int:
    """Area-weighted greedy cover count up to ``tau_cov`` of coverable area (diagnostic metric)."""
    csr = vis.tocsr()
    seen_any = np.asarray(csr.sum(axis=1)).ravel() > 0
    cov_area = float(areas[seen_any].sum())
    if cov_area <= 0.0:
        return 0
    target = tau_cov * cov_area
    rem = np.where(seen_any, areas, 0.0).copy()
    covered = 0.0
    csc = csr.tocsc()
    chosen = 0
    while covered + 1e-12 < target:
        gains = np.asarray(rem @ csc).ravel()
        best = int(np.argmax(gains))
        if gains[best] <= 1e-12:
            break
        chosen += 1
        covered += float(gains[best])
        face_rows = csc.indices[csc.indptr[best] : csc.indptr[best + 1]]
        rem[face_rows] = 0.0
    return chosen


def environment_info() -> dict[str, Any]:
    return {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "processor": platform.processor(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
    }


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


# ---------------------------------------------------------------------------
# 1. Scaling study: BVH vs Brute-Force across |F| and |V|
# ---------------------------------------------------------------------------

def _cylinder_with_faces(approx_faces: int) -> Mesh:
    # Total faces = 2 * n_ang * n_z + 2 * n_ang * (2 * n_rad - 1)
    # With n_rad = 2 and n_z = round(sqrt(approx_faces / 12)): controllable smooth scaling
    n_z = max(2, int(round((approx_faces / 12.0) ** 0.5)))
    n_ang = max(12, int(round(approx_faces / (2 * (n_z + 3)))))
    v, f = _make_cylinder(radius=5.0, height=12.0, n_ang=n_ang, n_z=n_z, n_rad=2)
    return Mesh.from_indexed(v, f, name=f"cyl_{len(f)}", weld=True)


def run_scaling(cfg: dict[str, Any], out_dir: Path) -> dict[str, Any]:
    sc = cfg["scaling"]
    cam = Camera.from_spec(cfg["camera"])
    repeats = int(sc.get("repeats", 3))

    face_rows: list[dict[str, Any]] = []
    fixed_v = int(sc["fixed_views"])
    for target_f in sc["face_targets"]:
        mesh = _cylinder_with_faces(int(target_f))
        cands = generate_candidates(mesh, fixed_v, seed=0, mode="hybrid", cam=cam)

        for method in ("bvh", "bruteforce"):
            # Warmup + median timing WITHOUT tracemalloc
            times = []
            last_cnt: dict[str, Any] = {}
            bvh_times = []
            for _ in range(repeats):
                cnt: dict[str, Any] = {}
                t_b0 = time.perf_counter()
                bvh = BVH.from_mesh(mesh) if method == "bvh" else None
                t_bvh = time.perf_counter() - t_b0

                t0 = time.perf_counter()
                vis = visibility_matrix(mesh, cands, cam, method=method, bvh=bvh, counters=cnt)
                t_vis = time.perf_counter() - t0
                bvh_times.append(t_bvh)
                times.append(t_bvh + t_vis)
                last_cnt = cnt

            # Separate pass WITH tracemalloc for peak memory
            tracemalloc.start()
            _ = visibility_matrix(mesh, cands, cam, method=method)
            _, peak_bytes = tracemalloc.get_traced_memory()
            tracemalloc.stop()

            csr_bytes = int(vis.data.nbytes + vis.indices.nbytes + vis.indptr.nbytes)
            dense_bytes = int(vis.shape[0] * vis.shape[1])
            rays = max(1, int(last_cnt["rays_cast"]))
            face_rows.append(
                {
                    "n_faces": len(mesh.faces),
                    "n_views": fixed_v,
                    "method": method,
                    "time_total_s": float(np.median(times)),
                    "time_bvh_build_s": float(np.median(bvh_times)),
                    "rays_cast": int(last_cnt["rays_cast"]),
                    "nnz": int(vis.nnz),
                    "density_pct": 100.0 * int(vis.nnz) / (len(mesh.faces) * fixed_v),
                    "bvh_node_visits": int(last_cnt["bvh_node_visits"]),
                    "ray_tri_tests": int(last_cnt["ray_tri_tests"]),
                    "node_visits_per_ray": float(last_cnt["bvh_node_visits"]) / rays,
                    "tri_tests_per_ray": float(last_cnt["ray_tri_tests"]) / rays,
                    "csr_kb": csr_bytes / 1024.0,
                    "dense_kb": dense_bytes / 1024.0,
                    "peak_mem_mb": peak_bytes / (1024.0 * 1024.0),
                }
            )

    view_rows: list[dict[str, Any]] = []
    mbs_mesh = load_mesh("mbs", target_faces=int(sc["fixed_faces_mesh_target"]))
    bvh_mbs = BVH.from_mesh(mbs_mesh)
    for n_v in sc["view_targets"]:
        cands = generate_candidates(mbs_mesh, int(n_v), seed=0, mode="hybrid", cam=cam)
        times = []
        last_cnt = {}
        for _ in range(repeats):
            cnt = {}
            t0 = time.perf_counter()
            vis = visibility_matrix(mbs_mesh, cands, cam, method="bvh", bvh=bvh_mbs, counters=cnt)
            times.append(time.perf_counter() - t0)
            last_cnt = cnt
        csr_bytes = int(vis.data.nbytes + vis.indices.nbytes + vis.indptr.nbytes)
        view_rows.append(
            {
                "n_faces": len(mbs_mesh.faces),
                "n_views": int(n_v),
                "time_vis_s": float(np.median(times)),
                "rays_cast": int(last_cnt["rays_cast"]),
                "nnz": int(vis.nnz),
                "density_pct": 100.0 * int(vis.nnz) / (len(mbs_mesh.faces) * int(n_v)),
                "bvh_node_visits": int(last_cnt["bvh_node_visits"]),
                "ray_tri_tests": int(last_cnt["ray_tri_tests"]),
                "csr_kb": csr_bytes / 1024.0,
                "dense_kb": (len(mbs_mesh.faces) * int(n_v)) / 1024.0,
            }
        )

    _write_csv(out_dir / "scaling_faces.csv", face_rows)
    _write_csv(out_dir / "scaling_views.csv", view_rows)

    bvh_f = [r for r in face_rows if r["method"] == "bvh"]
    bf_f = [r for r in face_rows if r["method"] == "bruteforce"]
    fits = {
        "faces_bruteforce_tri_tests_per_ray": fit_loglog(
            [r["n_faces"] for r in bf_f], [r["tri_tests_per_ray"] for r in bf_f]
        ),
        "faces_bvh_tri_tests_per_ray": fit_loglog(
            [r["n_faces"] for r in bvh_f], [r["tri_tests_per_ray"] for r in bvh_f]
        ),
        "faces_bvh_node_visits_per_ray": fit_loglog(
            [r["n_faces"] for r in bvh_f], [r["node_visits_per_ray"] for r in bvh_f]
        ),
        "faces_bruteforce_time": fit_loglog(
            [r["n_faces"] for r in bf_f], [r["time_total_s"] for r in bf_f]
        ),
        "faces_bvh_time": fit_loglog(
            [r["n_faces"] for r in bvh_f], [r["time_total_s"] for r in bvh_f]
        ),
        "views_bvh_time": fit_loglog(
            [r["n_views"] for r in view_rows], [r["time_vis_s"] for r in view_rows]
        ),
        "views_bvh_node_visits": fit_loglog(
            [r["n_views"] for r in view_rows], [r["bvh_node_visits"] for r in view_rows]
        ),
    }
    (out_dir / "scaling_fits.json").write_text(json.dumps(fits, indent=2), encoding="utf-8")
    return {"face_rows": face_rows, "view_rows": view_rows, "fits": fits}


# ---------------------------------------------------------------------------
# 2. Profiling and 4-check funnel breakdown
# ---------------------------------------------------------------------------

def run_profiling(cfg: dict[str, Any], out_dir: Path) -> dict[str, Any]:
    pr = cfg["profiling"]
    cam = Camera.from_spec(cfg["camera"])
    n_views = int(pr["n_views"])

    t0 = time.perf_counter()
    mesh = load_mesh(pr["mesh"], target_faces=pr.get("target_faces"))
    t_load = time.perf_counter() - t0

    t0 = time.perf_counter()
    bvh = BVH.from_mesh(mesh)
    t_bvh = time.perf_counter() - t0

    cand_cnt: dict[str, Any] = {}
    t0 = time.perf_counter()
    cands = generate_candidates(mesh, n_views, seed=0, mode="hybrid", cam=cam, counters=cand_cnt)
    t_cand = time.perf_counter() - t0

    vis_cnt: dict[str, Any] = {}
    prof = cProfile.Profile()
    t0 = time.perf_counter()
    prof.enable()
    vis = visibility_matrix(mesh, cands, cam, method="bvh", bvh=bvh, counters=vis_cnt)
    prof.disable()
    t_vis = time.perf_counter() - t0

    stats = pstats.Stats(prof)
    total_prof_t = max(stats.total_tt, 1e-12)
    top_funcs = []
    for func_key, (cc, nc, tt, ct, _) in sorted(stats.stats.items(), key=lambda kv: kv[1][2], reverse=True)[:10]:
        filename, lineno, funcname = func_key
        top_funcs.append(
            {
                "function": f"{Path(filename).name}:{lineno}:{funcname}",
                "calls": int(nc),
                "tottime_s": float(tt),
                "tottime_pct": 100.0 * float(tt) / total_prof_t,
                "cumtime_s": float(ct),
                "cumtime_pct": 100.0 * float(ct) / total_prof_t,
            }
        )

    tot_pairs = int(vis_cnt["total_pairs"])
    summary = {
        "mesh": pr["mesh"],
        "n_faces": len(mesh.faces),
        "n_views": n_views,
        "times_s": {
            "load_mesh": t_load,
            "bvh_build": t_bvh,
            "generate_candidates": t_cand,
            "visibility_matrix": t_vis,
            "total": t_load + t_bvh + t_cand + t_vis,
        },
        "funnel": {
            "total_pairs": tot_pairs,
            "pass_range": int(vis_cnt["pass_range"]),
            "pass_range_pct": 100.0 * vis_cnt["pass_range"] / tot_pairs,
            "pass_frustum": int(vis_cnt["pass_frustum"]),
            "pass_frustum_pct": 100.0 * vis_cnt["pass_frustum"] / tot_pairs,
            "pass_incidence_rays_cast": int(vis_cnt["rays_cast"]),
            "pass_incidence_pct": 100.0 * vis_cnt["rays_cast"] / tot_pairs,
            "visible_nnz": int(vis.nnz),
            "visible_pct": 100.0 * vis.nnz / tot_pairs,
            "occluded_rays": int(vis_cnt["rays_cast"] - vis.nnz),
            "occluded_of_rays_pct": 100.0 * (vis_cnt["rays_cast"] - vis.nnz) / max(1, vis_cnt["rays_cast"]),
        },
        "counters": {"candidates": cand_cnt, "visibility": vis_cnt},
        "cprofile_top_tottime": top_funcs,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "profiling.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


# ---------------------------------------------------------------------------
# 3. Ablation: sampling strategy (normal, uniform, hybrid) and |V| (30 seeds)
# ---------------------------------------------------------------------------

def run_ablation(cfg: dict[str, Any], out_dir: Path) -> dict[str, Any]:
    ab = cfg["ablation"]
    n_seeds = int(ab["seeds"])
    modes: list[str] = list(ab["modes"])
    v_budgets: list[int] = [int(v) for v in ab["view_counts"]]
    default_v = int(ab["default_views"])

    run_rows: list[dict[str, Any]] = []

    for m_spec in ab["meshes"]:
        mesh_name = m_spec["name"]
        cam = Camera.from_spec(m_spec.get("camera", cfg["camera"]))
        mesh = load_mesh(m_spec["path"], target_faces=m_spec.get("target_faces"))
        bvh = BVH.from_mesh(mesh)

        # Part A: mode comparison at default_v across 30 seeds
        for mode in modes:
            for seed in range(n_seeds):
                c_cnt: dict[str, Any] = {}
                v_cnt: dict[str, Any] = {}
                t0 = time.perf_counter()
                cands = generate_candidates(
                    mesh, default_v, seed=seed, mode=mode, cam=cam, counters=c_cnt
                )
                vis = visibility_matrix(mesh, cands, cam, method="bvh", bvh=bvh, counters=v_cnt)
                dt = time.perf_counter() - t0
                k95 = _greedy_cover_count(vis, mesh.areas, tau_cov=0.95)
                k100 = _greedy_cover_count(vis, mesh.areas, tau_cov=1.0)
                run_rows.append(
                    {
                        "study": "mode",
                        "mesh": mesh_name,
                        "n_faces": len(mesh.faces),
                        "mode": mode,
                        "n_views": default_v,
                        "seed": seed,
                        "coverable_pct": 100.0 * float(v_cnt["coverable_area_fraction"]),
                        "nnz": int(vis.nnz),
                        "faces_per_view": float(vis.nnz) / default_v,
                        "greedy_k95": k95,
                        "greedy_k100": k100,
                        "acceptance_rate_pct": 100.0 * float(c_cnt["acceptance_rate"]),
                        "rejected_inside": int(c_cnt["rejected_inside"]),
                        "rays_cast": int(v_cnt["rays_cast"]),
                        "time_s": dt,
                    }
                )

        # Part B: |V| sensitivity under hybrid and normal across 30 seeds
        if m_spec.get("sweep_views", False):
            for n_v in v_budgets:
                if n_v == default_v:
                    continue
                for mode in ("normal", "hybrid", "uniform"):
                    for seed in range(n_seeds):
                        v_cnt = {}
                        t0 = time.perf_counter()
                        cands = generate_candidates(mesh, n_v, seed=seed, mode=mode, cam=cam)
                        vis = visibility_matrix(mesh, cands, cam, method="bvh", bvh=bvh, counters=v_cnt)
                        dt = time.perf_counter() - t0
                        k95 = _greedy_cover_count(vis, mesh.areas, tau_cov=0.95)
                        k100 = _greedy_cover_count(vis, mesh.areas, tau_cov=1.0)
                        run_rows.append(
                            {
                                "study": "views",
                                "mesh": mesh_name,
                                "n_faces": len(mesh.faces),
                                "mode": mode,
                                "n_views": n_v,
                                "seed": seed,
                                "coverable_pct": 100.0 * float(v_cnt["coverable_area_fraction"]),
                                "nnz": int(vis.nnz),
                                "faces_per_view": float(vis.nnz) / n_v,
                                "greedy_k95": k95,
                                "greedy_k100": k100,
                                "acceptance_rate_pct": 100.0,
                                "rejected_inside": 0,
                                "rays_cast": int(v_cnt["rays_cast"]),
                                "time_s": dt,
                            }
                        )

    _write_csv(out_dir / "ablation_runs.csv", run_rows)

    # Summarise by (mesh, n_views, mode)
    groups: dict[tuple[str, int, str], list[dict[str, Any]]] = {}
    for r in run_rows:
        key = (r["mesh"], int(r["n_views"]), r["mode"])
        groups.setdefault(key, []).append(r)

    summary_rows: list[dict[str, Any]] = []
    for (mesh_name, n_v, mode), grp in sorted(groups.items()):
        cov = median_iqr([g["coverable_pct"] for g in grp])
        k95 = median_iqr([g["greedy_k95"] for g in grp])
        k100 = median_iqr([g["greedy_k100"] for g in grp])
        fpv = median_iqr([g["faces_per_view"] for g in grp])
        tm = median_iqr([g["time_s"] for g in grp])
        summary_rows.append(
            {
                "mesh": mesh_name,
                "n_faces": grp[0]["n_faces"],
                "n_views": n_v,
                "mode": mode,
                "n_seeds": len(grp),
                "coverable_med": round(cov["median"], 2),
                "coverable_q1": round(cov["q1"], 2),
                "coverable_q3": round(cov["q3"], 2),
                "greedy_k95_med": round(k95["median"], 2),
                "greedy_k95_q1": round(k95["q1"], 2),
                "greedy_k95_q3": round(k95["q3"], 2),
                "greedy_k100_med": round(k100["median"], 2),
                "faces_per_view_med": round(fpv["median"], 2),
                "time_med_s": round(tm["median"], 4),
            }
        )
    _write_csv(out_dir / "ablation_summary.csv", summary_rows)

    # Paired Wilcoxon tests at default_v across meshes with Holm step-down per metric
    test_rows: list[dict[str, Any]] = []
    pairs = [("normal", "uniform"), ("hybrid", "uniform"), ("hybrid", "normal")]
    for metric in ("coverable_pct", "greedy_k95"):
        raw_ps: list[float] = []
        pending: list[dict[str, Any]] = []
        for m_spec in ab["meshes"]:
            mname = m_spec["name"]
            for ma, mb in pairs:
                ga = sorted(groups[(mname, default_v, ma)], key=lambda x: x["seed"])
                gb = sorted(groups[(mname, default_v, mb)], key=lambda x: x["seed"])
                va = np.array([x[metric] for x in ga], dtype=np.float64)
                vb = np.array([x[metric] for x in gb], dtype=np.float64)
                st = paired_wilcoxon_summary(va, vb)
                raw_ps.append(st["p_raw"])
                pending.append(
                    {
                        "metric": metric,
                        "mesh": mname,
                        "n_views": default_v,
                        "pair": f"{ma} vs {mb}",
                        "median_a": round(float(np.median(va)), 3),
                        "median_b": round(float(np.median(vb)), 3),
                        "median_diff": round(st["median_diff"], 3),
                        "wilcoxon_stat": st["stat"],
                        "p_raw": st["p_raw"],
                    }
                )
        adj_ps = holm_adjust(raw_ps)
        for row, p_holm in zip(pending, adj_ps):
            row["p_holm"] = p_holm
            row["significant_005"] = bool(p_holm < 0.05)
            test_rows.append(row)

    _write_csv(out_dir / "ablation_tests.csv", test_rows)
    return {"summary": summary_rows, "tests": test_rows}


# ---------------------------------------------------------------------------
# 4. Six-level QEM simplification on two real benchmark structures
# ---------------------------------------------------------------------------

def run_simplification(cfg: dict[str, Any], out_dir: Path) -> list[dict[str, Any]]:
    sm = cfg["simplification"]
    n_seeds = int(sm["seeds"])
    n_views = int(sm["n_views"])
    rows: list[dict[str, Any]] = []

    for item in sm["meshes"]:
        mname = item["name"]
        cam = Camera.from_spec(item.get("camera", cfg["camera"]))
        full_mesh = load_mesh(item["path"], target_faces=None)
        orig_area = float(full_mesh.areas.sum())

        for target in item["levels"]:
            qem_cnt: dict[str, Any] = {}
            t0 = time.perf_counter()
            mesh_lvl = simplify_mesh(full_mesh, int(target), counters=qem_cnt) if target else full_mesh
            t_qem = time.perf_counter() - t0
            bvh = BVH.from_mesh(mesh_lvl)

            covs, k95s, vis_times, nnzs = [], [], [], []
            for seed in range(n_seeds):
                cands = generate_candidates(mesh_lvl, n_views, seed=seed, mode="hybrid", cam=cam)
                vcnt: dict[str, Any] = {}
                tv0 = time.perf_counter()
                vis = visibility_matrix(mesh_lvl, cands, cam, method="bvh", bvh=bvh, counters=vcnt)
                vis_times.append(time.perf_counter() - tv0)
                covs.append(100.0 * float(vcnt["coverable_area_fraction"]))
                k95s.append(_greedy_cover_count(vis, mesh_lvl.areas, tau_cov=0.95))
                nnzs.append(int(vis.nnz))

            cov_st = median_iqr(covs)
            k95_st = median_iqr(k95s)
            rows.append(
                {
                    "mesh": mname,
                    "target_faces": int(target) if target else len(full_mesh.faces),
                    "actual_faces": len(mesh_lvl.faces),
                    "area_m2": round(float(mesh_lvl.areas.sum()), 2),
                    "area_ratio_pct": round(100.0 * float(mesh_lvl.areas.sum()) / orig_area, 2),
                    "qem_collapses": int(qem_cnt.get("collapses", 0)),
                    "time_qem_s": round(t_qem, 5),
                    "time_vis_med_s": round(float(np.median(vis_times)), 5),
                    "nnz_med": round(float(np.median(nnzs)), 1),
                    "coverable_med_pct": round(cov_st["median"], 2),
                    "greedy_k95_med": round(k95_st["median"], 2),
                    "greedy_k95_q1": round(k95_st["q1"], 2),
                    "greedy_k95_q3": round(k95_st["q3"], 2),
                }
            )

    _write_csv(out_dir / "simplification.csv", rows)
    return rows


# ---------------------------------------------------------------------------
# 5. Candidate density: how many candidates per square metre are enough
# ---------------------------------------------------------------------------

DENSITIES = (0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6)
PLATEAU_GAIN = 0.01  # doubling the density must add less than one percentage point of coverable area


def plateau_density(coverable: dict[str, dict[float, float]], gain: float = PLATEAU_GAIN) -> float | None:
    """Smallest density whose doubling adds less than ``gain`` coverable area on every mesh.

    ``coverable[mesh][density]`` is the median coverable fraction. Only densities whose double is also
    in the grid can be judged. Returns None when no density qualifies.
    """
    grid = sorted(set.intersection(*(set(map(float, per_mesh)) for per_mesh in coverable.values())))
    for rho in grid:
        twice = min(grid, key=lambda g: abs(g - 2.0 * rho))
        if abs(twice - 2.0 * rho) > 1e-9:
            continue
        if all(per_mesh[twice] - per_mesh[rho] < gain for per_mesh in coverable.values()):
            return rho
    return None


def run_density(cfg: dict[str, Any], out_dir: Path, densities=DENSITIES, seeds: int = 10) -> dict[str, Any]:
    """Coverable area and set-cover size against candidates per m2, with the voxel feasibility of routing."""
    from routing import build_voxels
    from setcover import set_cover

    cam = cfg["camera"]
    vox = cfg["voxels"]
    vox_opts = {k: v for k, v in vox.items() if k not in ("res", "inflate")}
    mode, tau, limit = cfg["candidates"]["mode"], cfg["tau"], cfg.get("budget_seconds", 10)
    rows: list[dict[str, Any]] = []
    for m_spec in cfg["meshes"]:
        mesh = load_mesh(m_spec["path"], target_faces=m_spec.get("target_faces"))
        area = float(mesh.areas.sum())
        grid = build_voxels(mesh, vox["res"], vox["inflate"], **vox_opts)
        for rho in densities:
            n = candidate_count(mesh, rho, floor=1)
            for seed in range(seeds):
                cnt: dict[str, Any] = {}
                cands = generate_candidates(mesh, n, seed, mode, cam=cam, is_free=grid.is_free, counters=cnt)
                vis = visibility_matrix(mesh, cands, cam)
                seen = np.asarray(vis.sum(axis=1)).ravel() > 0
                row = {"mesh": m_spec["name"], "density": rho, "seed": seed, "n": n, "area_m2": area,
                       "coverable": float(mesh.areas[seen].sum() / area),
                       "rejected_infeasible": cnt["rejected_infeasible"], "rejected_inside": cnt["rejected_inside"]}
                row["greedy_size"] = len(set_cover(vis, mesh.areas, tau, "greedy"))
                t0 = time.perf_counter()
                try:
                    ilp: dict[str, Any] = {}
                    row["ilp_size"] = len(set_cover(vis, mesh.areas, tau, "ilp", counters=ilp, time_limit=limit))
                    row["ilp_status"] = ilp.get("ilp_status", "")
                except RuntimeError:
                    row["ilp_size"], row["ilp_status"] = float("nan"), "no_solution"
                row["ilp_s"] = time.perf_counter() - t0
                rows.append(row)
            print(f"{m_spec['name']} density {rho}: n={n}", flush=True)
    _write_csv(out_dir / "density.csv", rows)

    summary: list[dict[str, Any]] = []
    coverable: dict[str, dict[float, float]] = {}
    for m_spec in cfg["meshes"]:
        for rho in densities:
            g = [r for r in rows if r["mesh"] == m_spec["name"] and r["density"] == rho]
            cov = median_iqr([r["coverable"] for r in g])
            coverable.setdefault(m_spec["name"], {})[rho] = cov["median"]
            sizes = [r["greedy_size"] - r["ilp_size"] for r in g if r["ilp_status"] == "optimal"]
            summary.append({
                "mesh": m_spec["name"], "density": rho, "n": g[0]["n"], "seeds": len(g),
                "coverable_median": cov["median"], "coverable_q1": cov["q1"], "coverable_q3": cov["q3"],
                "greedy_size_median": float(np.median([r["greedy_size"] for r in g])),
                "ilp_size_median": float(np.nanmedian([r["ilp_size"] for r in g])),
                "greedy_minus_ilp_median": float(np.median(sizes)) if sizes else float("nan"),
                "ilp_optimal_runs": sum(r["ilp_status"] == "optimal" for r in g),
                "ilp_s_median": float(np.median([r["ilp_s"] for r in g])),
                "rejected_infeasible_median": float(np.median([r["rejected_infeasible"] for r in g])),
            })
    _write_csv(out_dir / "density_summary.csv", summary)
    choice = {"plateau_density": plateau_density(coverable), "gain_threshold": PLATEAU_GAIN, "seeds": seeds,
              "densities": list(densities)}
    (out_dir / "density_choice.json").write_text(json.dumps(choice, indent=2), encoding="utf-8")
    return {"summary": summary, "choice": choice}


# ---------------------------------------------------------------------------
# 6. Export the shared Vis_<mesh>_<seed>.npz caches of the pipeline config
# ---------------------------------------------------------------------------

def run_export_cache(cfg: dict[str, Any]) -> int:
    """Run the runner's own ``prepare_instance`` for every (mesh, seed); it writes the Vis cache."""
    from experiments.runner import default_stages, prepare_instance

    stages = default_stages()
    seeds = list(range(cfg["seeds"])) if isinstance(cfg["seeds"], int) else list(cfg["seeds"])
    count = 0
    for mesh_cfg in cfg["meshes"]:
        for seed in seeds:
            prepare_instance(mesh_cfg, seed, cfg, stages)
            count += 1
    return count


def _load_config(path: str) -> dict[str, Any]:
    text = Path(path).read_text(encoding="utf-8")
    if path.endswith((".yaml", ".yml")):
        import yaml

        return yaml.safe_load(text)
    return json.loads(text)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Run TV1 geometry empirical studies.")
    parser.add_argument(
        "command",
        choices=["all", "scaling", "profiling", "ablation", "simplification", "density", "export-cache"],
        help="Study stage to run.",
    )
    parser.add_argument("--config", default="configs/geometry_study.json",
                        help="JSON study config; density and export-cache take configs/pipeline.yaml.")
    parser.add_argument("--seeds", type=int, default=10, help="Seeds per density for the density command.")
    parser.add_argument("--out", default=None, help="Output directory (defaults to config['out']).")
    args = parser.parse_args(argv)

    cfg = _load_config(args.config)
    out_dir = Path(args.out or cfg.get("out", "results/tv1"))
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "env.json").write_text(
        json.dumps({**environment_info(), "config": cfg}, indent=2), encoding="utf-8"
    )

    if args.command in ("all", "scaling"):
        res = run_scaling(cfg, out_dir)
        print("Scaling fits:", json.dumps(res["fits"], indent=2))
    if args.command in ("all", "profiling"):
        prof = run_profiling(cfg, out_dir)
        print("Profiling times (s):", prof["times_s"])
        print("Funnel (%):", {k: round(v, 2) for k, v in prof["funnel"].items() if k.endswith("_pct")})
    if args.command in ("all", "ablation"):
        ab = run_ablation(cfg, out_dir)
        print(f"Ablation wrote {len(ab['summary'])} summary rows and {len(ab['tests'])} paired tests.")
    if args.command in ("all", "simplification"):
        sm = run_simplification(cfg, out_dir)
        print(f"Simplification wrote {len(sm)} rows across benchmark levels.")
    if args.command == "density":
        res = run_density(cfg, out_dir, seeds=args.seeds)
        print("Density choice:", json.dumps(res["choice"]))
    if args.command == "export-cache":
        print(f"Wrote {run_export_cache(cfg)} Vis cache archives to {cfg['cache_dir']}.")

if __name__ == "__main__":
    main()
