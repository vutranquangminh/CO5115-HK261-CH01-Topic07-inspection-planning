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
import hashlib
import importlib
import inspect
import json
import platform
import subprocess
import os
from importlib.metadata import version
import time
import tracemalloc
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .flight import flight_metrics, overlap_fraction
from .stats import pairwise_wilcoxon, summarize

SUMMARY_METRICS = ("coverage", "coverage_of_coverable", "overlap", "n_viewpoints", "tour_length", "n_turns",
                   "turn_angle_deg", "flight_time_s", "time_total")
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
    variadic = any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values())
    kwargs = {k: v for k, v in optional.items() if variadic or k in params}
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


def _run_cache_dir(cfg: dict) -> Path | None:
    """Keep visibility caches separate when geometry or camera inputs change."""
    root = cfg.get("cache_dir")
    if not root:
        return None
    inputs = {key: cfg.get(key) for key in ("meshes", "candidates", "camera", "voxels")}
    encoded = json.dumps(inputs, sort_keys=True, separators=(",", ":"), default=str).encode()
    return Path(root) / ("run-" + hashlib.sha256(encoded).hexdigest()[:12])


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
    voxel_opts = {k: v for k, v in vox_cfg.items() if k not in ("res", "inflate")}
    voxels = timed("voxels", stages["build_voxels"], mesh, vox_cfg["res"], vox_cfg["inflate"], **voxel_opts)
    counters["voxels"].update(getattr(voxels, "stats", {}))
    if "density" in cand_cfg:  # candidates per m2 of surface, with "n" as the minimum
        from geometry import candidate_count

        n = candidate_count(mesh, cand_cfg["density"], floor=cand_cfg["n"])
    else:
        n = cand_cfg["n"]
    cands = timed("candidates", stages["generate_candidates"], mesh, n, seed, cand_cfg["mode"],
                  cam=cfg["camera"], is_free=getattr(voxels, "is_free", None))
    # For stand-in stages that ignore is_free; the real sampler never proposes a blocked viewpoint.
    if hasattr(voxels, "is_free"):
        valid = voxels.is_free(cands)
        counters["candidates"]["rejected"] = int((~valid).sum())
        cands = np.asarray(cands)[valid]
        if not len(cands):
            raise ValueError("no free viewpoints")
    vis = timed("visibility", stages["visibility_matrix"], mesh, cands, cfg["camera"])
    cache_dir = _run_cache_dir(cfg)
    if cache_dir:
        from geometry import save_visibility_cache
        save_visibility_cache(mesh_cfg["name"], seed, vis, cands=cands, areas=mesh.areas,
                              cache_dir=cache_dir)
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
             distance_options: dict | None = None, *, pipeline=None, budget=None, cache_dir=None,
             flight: dict | None = None) -> dict:
    """Run one pipeline on a prepared instance.

    Returns coverage, overlap, n_viewpoints, tour_length, time_per_phase, peak_mem (bytes, 0 when
    memory tracing is off) and counters per phase. With ``flight`` limits and a real voxel grid it also
    returns the turns and flight time of the flown path; measuring them is not counted in any phase.
    The set cover and the distance matrix are computed once per instance and reused by pipelines that share them; their
    recorded time is that of the first computation.
    """
    tracing = tracemalloc.is_tracing()
    if tracing:
        tracemalloc.reset_peak()
    times = dict(instance.times)
    counters = {phase: dict(c) for phase, c in instance.counters.items()}

    pipeline = pipeline or {}
    cover_opts = dict(pipeline.get("setcover_options", {}))
    tsp_opts = dict(pipeline.get("tsp_options", {}))
    if "seed" in inspect.signature(stages["set_cover"]).parameters:
        cover_opts["seed"] = instance.seed
    if "seed" in inspect.signature(stages["solve_tour"]).parameters:
        tsp_opts["seed"] = instance.seed
    if tsp_method == "lkh":
        # LKH interprets zero as a request for a random seed.
        tsp_opts["seed"] = instance.seed + 1
    if budget is not None:
        if setcover_method == "ilp":
            cover_opts["time_limit"] = budget
        if tsp_method == "lkh":
            tsp_opts["time_limit"] = budget
    cover_key = (setcover_method, tau, json.dumps(cover_opts, sort_keys=True))
    if cover_key not in instance.cover_cache:
        start = time.perf_counter()
        selected, counted = _call(stages["set_cover"], instance.vis, instance.areas, tau, setcover_method, **cover_opts)
        instance.cover_cache[cover_key] = ([int(v) for v in selected], time.perf_counter() - start, counted)
    selected, times["setcover"], counters["setcover"] = instance.cover_cache[cover_key]

    if counters["setcover"].get("ilp_status", "optimal") != "optimal":
        raise RuntimeError("ILP did not certify optimality")
    key = (tuple(selected), json.dumps(distance_options, sort_keys=True))
    if key not in instance.distance_cache:
        start = time.perf_counter()
        D, counted = _call(stages["distance_matrix"], instance.cands[selected, :3], instance.voxels,
                           **(distance_options or {}))
        instance.distance_cache[key] = (np.asarray(D), time.perf_counter() - start, counted)
    D, times["distance"], counters["distance"] = instance.distance_cache[key]

    if counters["distance"].get("n_snapped", 0):
        raise ValueError("visibility invalid after snapping")
    if cache_dir:
        from routing import save_distance_matrix
        path = save_distance_matrix(D, instance.mesh_name, instance.seed, Path(cache_dir) / pipeline["name"])
        np.save(path.with_suffix(".indices.npy"), selected)

    start = time.perf_counter()
    tour, counters["tsp"] = _call(stages["solve_tour"], D, tsp_method, start=0, **tsp_opts)
    times["tsp"] = time.perf_counter() - start

    if budget is not None and max(times["setcover"], times["tsp"]) > budget:
        raise TimeoutError("solver exceeded per-stage wall-clock budget")
    if "seed" in tsp_opts:
        counters["tsp"]["seed"] = tsp_opts["seed"]
    peak = max(instance.peak_mem, tracemalloc.get_traced_memory()[1]) if tracing else 0
    flown = {}
    if flight and hasattr(instance.voxels, "expanded_to"):
        from routing import leg_polylines

        order = list(tour)[:len(D)]
        points = instance.cands[selected]
        legs = leg_polylines(points[:, :3], instance.voxels, D, order,
                             smooth=(distance_options or {}).get("smooth", True))
        flown = flight_metrics(legs, points[order, 3], **flight)
    return {
        **flown,
        "coverage": coverage(instance.vis, instance.areas, selected),
        "overlap": overlap_fraction(instance.vis, instance.areas, selected),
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
        "coverage": result["coverage"], "overlap": result["overlap"], "n_viewpoints": result["n_viewpoints"],
        "tour_length": result["tour_length"],
        "time_total": sum(result["time_per_phase"].values()),
        "peak_mem_mb": result["peak_mem"] / 2**20,
    }
    row.update({k: result[k] for k in ("flown_length", "n_turns", "turn_angle_deg", "flight_time_s")
                if k in result})
    row.update({f"time_{phase}": t for phase, t in result["time_per_phase"].items()})
    for phase, counted in result["counters"].items():
        row.update({f"cnt_{phase}_{k}": v for k, v in counted.items() if isinstance(v, (int, float))})
    return row


def _run_instance(job) -> tuple[list[dict], list[str]]:
    """Every pipeline on one (mesh, seed). Returns the rows and the log lines."""
    mesh_cfg, seed, cfg, stages = job
    tau = cfg["tau"]
    rows, messages = [], []
    if cfg.get("measure_memory", False):
        tracemalloc.start()
    try:
        instance = prepare_instance(mesh_cfg, seed, cfg, stages)
        coverable = coverage(instance.vis, instance.areas, range(len(instance.cands)))
        for pipeline in cfg["pipelines"]:
            try:
                result = evaluate(instance, pipeline["setcover"], pipeline["tsp"], tau, stages,
                                  cfg.get("distance"), pipeline=pipeline, budget=cfg.get("budget_seconds"),
                                  cache_dir=_run_cache_dir(cfg), flight=cfg.get("flight"))
                row = _flatten(mesh_cfg["name"], seed, pipeline, tau, result)
                fraction = row["coverage"] / coverable if coverable else 0.
                row.update(coverable_fraction=coverable, coverage_of_coverable=fraction,
                           target_met=fraction + 1e-9 >= tau, status="ok")
                if not row["target_met"]:
                    messages.append(f"{row['pipeline']} missed coverage target on {row['mesh']} seed {seed}")
            except (RuntimeError, ValueError, OSError, subprocess.SubprocessError) as exc:
                row = dict(mesh=mesh_cfg["name"], seed=seed, pipeline=pipeline["name"],
                           status="failed", error=str(exc))
                messages.append(f"{row['pipeline']} failed: {exc}")
            rows.append(row)
    finally:
        if cfg.get("measure_memory", False):
            tracemalloc.stop()
    messages.append(f"{mesh_cfg['name']} seed {seed}: {len(cfg['pipelines'])} pipelines done")
    return rows, messages


def run_grid(cfg: dict, stages: dict | None = None, log=print, workers: int = 1) -> list[dict]:
    """Every pipeline on every (mesh, seed). Seeds are fixed by the config.

    ``workers`` processes take one (mesh, seed) each. The rows and their order do not depend on it; only the
    measured times do, because processes share the machine.
    """
    stages = stages or default_stages()
    seeds = list(range(cfg["seeds"])) if isinstance(cfg["seeds"], int) else list(cfg["seeds"])
    jobs = [(mesh_cfg, seed, cfg, stages) for mesh_cfg in cfg["meshes"] for seed in seeds]
    rows = []
    pool = ProcessPoolExecutor(max_workers=workers) if workers > 1 else None
    try:
        for done, messages in (pool.map if pool else map)(_run_instance, jobs):
            rows.extend(done)
            for message in messages:
                log(message)
    finally:
        if pool:
            pool.shutdown()
    return rows


def summarize_rows(rows: list[dict]) -> list[dict]:
    """Summarize every pipeline on the same successful seeds for each mesh."""
    by_mesh: dict = {}
    for row in rows:
        by_mesh.setdefault(row["mesh"], []).append(row)
    out = []
    for mesh, mesh_rows in by_mesh.items():
        pipelines = list(dict.fromkeys(r["pipeline"] for r in mesh_rows))
        valid = {
            pipeline: {r["seed"] for r in mesh_rows if r["pipeline"] == pipeline
                       and r.get("target_met", True) and r.get("status", "ok") == "ok"}
            for pipeline in pipelines
        }
        common = set.intersection(*(valid[pipeline] for pipeline in pipelines)) if pipelines else set()
        for pipeline in pipelines:
            group = [r for r in mesh_rows if r["pipeline"] == pipeline and r["seed"] in common
                     and r.get("target_met", True) and r.get("status", "ok") == "ok"]
            for metric in SUMMARY_METRICS:
                values = [r[metric] for r in group if metric in r]
                if values:
                    out.append({"mesh": mesh, "pipeline": pipeline, "metric": metric, **summarize(values)})
    return out


def exclusion_rows(rows: list[dict]) -> list[dict]:
    """List failed or below-target rows with the reason they were excluded."""
    excluded = []
    for row in rows:
        status = row.get("status", "ok")
        if status == "ok" and row.get("target_met", True):
            continue
        excluded.append({"mesh": row["mesh"], "pipeline": row["pipeline"], "seed": row["seed"],
                         "reason": row.get("error", "below_target" if status == "ok" else status)})
    return excluded


def significance_rows(rows: list[dict], alpha: float = 0.05) -> list[dict]:
    """Pairwise Wilcoxon signed-rank tests between pipelines, paired by seed, Holm per family."""
    out = []
    for mesh in dict.fromkeys(r["mesh"] for r in rows):
        on_mesh = [r for r in rows if r["mesh"] == mesh and r.get("status", "ok") == "ok"
                   and r.get("target_met", True)]
        for metric in TEST_METRICS:
            samples: dict = {}
            for row in sorted(on_mesh, key=lambda r: r["seed"]):
                by_seed = samples.setdefault(row["pipeline"], {})
                if row["seed"] in by_seed:
                    raise ValueError("duplicate seed for mesh and pipeline")
                by_seed[row["seed"]] = row[metric]
            for test in pairwise_wilcoxon(samples, alpha):
                out.append({"mesh": mesh, "metric": metric, **test})
    return out



def peak_rss() -> dict:
    """Process lifetime high-water marks, independent of Python allocation tracing."""
    try:
        import resource
    except ImportError:
        return {}
    scale = 1 if platform.system() == "Darwin" else 1024
    return {name: resource.getrusage(who).ru_maxrss * scale
            for name, who in (("runner_peak_rss_bytes", resource.RUSAGE_SELF),
                              ("children_peak_rss_bytes", resource.RUSAGE_CHILDREN))}


def environment_info() -> dict:
    """Hardware and library versions, recorded next to every result table."""
    import scipy

    def command(*args):
        try:
            return subprocess.check_output(args, text=True, stderr=subprocess.DEVNULL).strip()
        except (OSError, subprocess.SubprocessError):
            return None

    try:
        ram = os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
    except (AttributeError, ValueError, OSError):
        ram = command("sysctl", "-n", "hw.memsize")

    return {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "processor": command("sysctl", "-n", "machdep.cpu.brand_string") or platform.processor(),
        "ram_bytes": ram, "cpu_count": os.cpu_count(),
        "commit": command("git", "rev-parse", "HEAD"),
        "dirty": bool(command("git", "status", "--porcelain")),
        "packages": {name: version(name) for name in ("trimesh", "PyYAML", "networkx", "matplotlib")},
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
    }


def write_csv(path: Path, rows: list[dict], *, fieldnames=None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fieldnames or list(dict.fromkeys(key for row in rows for key in row))
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run_config(config_path: str, stages_spec: str | None = None, workers: int = 1) -> Path:
    """Run a YAML config and write runs.csv, summary.csv, tests.csv and env.json."""
    import yaml

    cfg = yaml.safe_load(Path(config_path).read_text())
    out = Path(cfg.get("out", "results/run"))
    env = {**environment_info(), "workers": workers}
    rows = run_grid(cfg, load_stages(stages_spec), workers=workers)
    env.update(peak_rss())
    write_csv(out / "runs.csv", rows)
    write_csv(out / "summary.csv", summarize_rows(rows))
    write_csv(out / "exclusions.csv", exclusion_rows(rows),
              fieldnames=("mesh", "pipeline", "seed", "reason"))
    tests = significance_rows(rows, cfg.get("alpha", 0.05))
    write_csv(out / "tests.csv", tests)
    (out / "env.json").write_text(json.dumps({**env, "config": cfg}, indent=2))
    return out
