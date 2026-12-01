"""Run pipelines over meshes and seeds, measure them, and write the result tables.

The stages are the frozen team interfaces:

    load_mesh(path, target_faces) -> mesh (.vertices, .faces, .normals, .areas)
    generate_candidates(mesh, n, seed, mode) -> (n, 5) array
    visibility_matrix(mesh, cands, cam) -> sparse (|F|, |V|) 0/1
    set_cover(Vis, areas, tau, method) -> list[int]
    build_voxels(mesh, res, inflate) -> VoxelGrid
    distance_matrix(points, voxels) -> (k, k) array
    solve_tour(D, method, start=0) -> list[int]
"""
from __future__ import annotations

import csv
import importlib
import inspect
import json
import platform
import time
import tracemalloc
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .stats import pairwise_wilcoxon, summarize

SUMMARY_METRICS = ("coverage", "n_viewpoints", "tour_length", "time_total")
TEST_METRICS = ("n_viewpoints", "tour_length")


def default_stages() -> dict:
    """The real modules of the project."""
    import geometry
    import routing
    import setcover
    import tsp

    return {
        "load_mesh": geometry.load_mesh,
        "generate_candidates": geometry.generate_candidates,
        "visibility_matrix": geometry.visibility_matrix,
        "set_cover": setcover.set_cover,
        "build_voxels": routing.build_voxels,
        "distance_matrix": routing.distance_matrix,
        "solve_tour": tsp.solve_tour,
    }


def load_stages(spec: str | None) -> dict:
    """Stages from ``"package.module:ATTRIBUTE"``, or the real modules when None."""
    if not spec:
        return default_stages()
    module, _, attribute = spec.partition(":")
    return dict(getattr(importlib.import_module(module), attribute or "STAGES"))


def _call(fn, *args, **optional):
    """Call a stage, passing only the optional keywords it declares.

    A stage that accepts ``counters`` gets a dict to fill. Returns (result, counters).
    """
    params = inspect.signature(fn).parameters
    counters: dict = {}
    kwargs = {k: v for k, v in optional.items() if k in params}
    if "counters" in params:
        kwargs["counters"] = counters
    return fn(*args, **kwargs), counters


@dataclass
class Instance:
    """Everything shared by the pipelines on one (mesh, seed)."""

    mesh_name: str
    seed: int
    mesh: object
    cands: np.ndarray
    vis: object
    areas: np.ndarray
    voxels: object
    times: dict
    counters: dict
    peak_mem: int = 0
    distance_cache: dict = field(default_factory=dict)
    cover_cache: dict = field(default_factory=dict)


def prepare_instance(mesh_cfg: dict, seed: int, cfg: dict, stages: dict) -> Instance:
    """Load the mesh, sample candidates, and build the visibility matrix and voxel grid."""
    times, counters = {}, {}

    def timed(phase: str, fn, *args, **optional):
        start = time.perf_counter()
        result, counted = _call(fn, *args, **optional)
        times[phase] = time.perf_counter() - start
        counters[phase] = counted
        return result

    cand_cfg, vox_cfg = cfg["candidates"], cfg["voxels"]
    if tracemalloc.is_tracing():
        tracemalloc.reset_peak()
    mesh = timed("load", stages["load_mesh"], mesh_cfg["path"], mesh_cfg.get("target_faces"))
    cands = timed("candidates", stages["generate_candidates"], mesh, cand_cfg["n"], seed, cand_cfg["mode"])
    vis = timed("visibility", stages["visibility_matrix"], mesh, cands, cfg["camera"])
    voxels = timed("voxels", stages["build_voxels"], mesh, vox_cfg["res"], vox_cfg["inflate"])
    peak = tracemalloc.get_traced_memory()[1] if tracemalloc.is_tracing() else 0
    return Instance(
        mesh_name=mesh_cfg["name"], seed=seed, mesh=mesh, cands=np.asarray(cands), vis=vis,
        areas=np.asarray(mesh.areas, dtype=float), voxels=voxels, times=times, counters=counters,
        peak_mem=peak,
    )


def coverage(vis, areas: np.ndarray, selected) -> float:
    """Area-weighted share of the surface seen by the selected viewpoints."""
    if len(selected) == 0:
        return 0.0
    seen = np.asarray(vis[:, list(selected)].sum(axis=1)).ravel() > 0
    return float(areas[seen].sum() / areas.sum())


def tour_length(D: np.ndarray, tour) -> float:
    """Length of the closed tour; ``tour`` must visit every index of ``D`` once."""
    order = list(tour)
    if len(order) > 1 and order[0] == order[-1]:
        order = order[:-1]
    if sorted(order) != list(range(len(D))):
        raise ValueError("tour is not a permutation of the selected viewpoints")
    return float(sum(D[a, b] for a, b in zip(order, order[1:] + order[:1])))


def evaluate(instance: Instance, setcover_method: str, tsp_method: str, tau: float, stages: dict,
             distance_options: dict | None = None) -> dict:
    """Run one pipeline on a prepared instance.

    Returns coverage, n_viewpoints, tour_length, time_per_phase, peak_mem (bytes, 0 when
    memory tracing is off) and counters per phase. The set cover and the distance matrix
    are computed once per instance and reused by pipelines that share them; their
    recorded time is that of the first computation.
    """
    tracing = tracemalloc.is_tracing()
    if tracing:
        tracemalloc.reset_peak()
    times = dict(instance.times)
    counters = {phase: dict(c) for phase, c in instance.counters.items()}

    cover_key = (setcover_method, tau)
    if cover_key not in instance.cover_cache:
        start = time.perf_counter()
        selected, counted = _call(stages["set_cover"], instance.vis, instance.areas, tau, setcover_method)
        instance.cover_cache[cover_key] = ([int(v) for v in selected], time.perf_counter() - start, counted)
    selected, times["setcover"], counters["setcover"] = instance.cover_cache[cover_key]

    key = tuple(selected)
    if key not in instance.distance_cache:
        start = time.perf_counter()
        D, counted = _call(stages["distance_matrix"], instance.cands[selected, :3], instance.voxels,
                           **(distance_options or {}))
        instance.distance_cache[key] = (np.asarray(D), time.perf_counter() - start, counted)
    D, times["distance"], counters["distance"] = instance.distance_cache[key]

    start = time.perf_counter()
    tour, counters["tsp"] = _call(stages["solve_tour"], D, tsp_method, start=0)
    times["tsp"] = time.perf_counter() - start

    peak = max(instance.peak_mem, tracemalloc.get_traced_memory()[1]) if tracing else 0
    return {
        "coverage": coverage(instance.vis, instance.areas, selected),
        "n_viewpoints": len(selected),
        "tour_length": tour_length(D, tour),
        "time_per_phase": times,
        "peak_mem": peak,
        "counters": counters,
    }


def _flatten(mesh: str, seed: int, pipeline: dict, tau: float, result: dict) -> dict:
    row = {
        "mesh": mesh, "seed": seed, "pipeline": pipeline["name"],
        "setcover": pipeline["setcover"], "tsp": pipeline["tsp"], "tau": tau,
        "coverage": result["coverage"], "n_viewpoints": result["n_viewpoints"],
        "tour_length": result["tour_length"],
        "time_total": sum(result["time_per_phase"].values()),
        "peak_mem_mb": result["peak_mem"] / 2**20,
    }
    row.update({f"time_{phase}": t for phase, t in result["time_per_phase"].items()})
    for phase, counted in result["counters"].items():
        row.update({f"cnt_{phase}_{k}": v for k, v in counted.items() if isinstance(v, (int, float))})
    return row


def run_grid(cfg: dict, stages: dict | None = None, log=print) -> list[dict]:
    """Every pipeline on every (mesh, seed). Seeds are fixed by the config."""
    stages = stages or default_stages()
    seeds = list(range(cfg["seeds"])) if isinstance(cfg["seeds"], int) else list(cfg["seeds"])
    tau = cfg["tau"]
    measure_memory = bool(cfg.get("measure_memory", False))
    rows = []
    if measure_memory:
        tracemalloc.start()
    try:
        for mesh_cfg in cfg["meshes"]:
            for seed in seeds:
                instance = prepare_instance(mesh_cfg, seed, cfg, stages)
                for pipeline in cfg["pipelines"]:
                    result = evaluate(instance, pipeline["setcover"], pipeline["tsp"], tau, stages,
                                      cfg.get("distance"))
                    rows.append(_flatten(mesh_cfg["name"], seed, pipeline, tau, result))
                log(f"{mesh_cfg['name']} seed {seed}: {len(cfg['pipelines'])} pipelines done")
    finally:
        if measure_memory:
            tracemalloc.stop()
    return rows


def summarize_rows(rows: list[dict]) -> list[dict]:
    """Median, IQR, mean and CI per (mesh, pipeline, metric)."""
    groups: dict = {}
    for row in rows:
        groups.setdefault((row["mesh"], row["pipeline"]), []).append(row)
    out = []
    for (mesh, pipeline), group in groups.items():
        for metric in SUMMARY_METRICS:
            out.append({"mesh": mesh, "pipeline": pipeline, "metric": metric,
                        **summarize([r[metric] for r in group])})
    return out


def significance_rows(rows: list[dict], alpha: float = 0.05) -> list[dict]:
    """Pairwise Wilcoxon signed-rank tests between pipelines, paired by seed, Holm per family."""
    out = []
    for mesh in dict.fromkeys(r["mesh"] for r in rows):
        on_mesh = [r for r in rows if r["mesh"] == mesh]
        for metric in TEST_METRICS:
            samples: dict = {}
            for row in sorted(on_mesh, key=lambda r: r["seed"]):
                samples.setdefault(row["pipeline"], []).append(row[metric])
            for test in pairwise_wilcoxon(samples, alpha):
                out.append({"mesh": mesh, "metric": metric, **test})
    return out



def environment_info() -> dict:
    """Hardware and library versions, recorded next to every result table."""
    import scipy

    return {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "processor": platform.processor(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
    }


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run_config(config_path: str, stages_spec: str | None = None) -> Path:
    """Run a YAML config and write runs.csv, summary.csv, tests.csv and env.json."""
    import yaml

    cfg = yaml.safe_load(Path(config_path).read_text())
    out = Path(cfg.get("out", "results/run"))
    rows = run_grid(cfg, load_stages(stages_spec))
    write_csv(out / "runs.csv", rows)
    write_csv(out / "summary.csv", summarize_rows(rows))
    tests = significance_rows(rows, cfg.get("alpha", 0.05))
    if tests:
        write_csv(out / "tests.csv", tests)
    (out / "env.json").write_text(json.dumps({**environment_info(), "config": cfg}, indent=2))
    return out
