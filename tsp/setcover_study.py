"""Phase 2 on the team pipeline: tours over the viewpoints chosen by greedy and by ILP set cover.

    python -m tsp.setcover_study [--config configs/pipeline.yaml] [--seeds 30] [--workers 15]

Meshes, candidates, camera, tau, voxels and distance options all come from TV4's pipeline
config, through experiments.runner.prepare_instance, so D is the matrix the pipeline uses.
For each (mesh, seed) and each set cover (lazy greedy, ILP), D is checked (symmetric, finite,
triangle inequality up to TRI_TOL * max D) and then solved by every method on the same D:
nn, 2opt (from nn), christofides, doubletree, lkh, and heldkarp when k <= 16.

Gap reference: Held-Karp (OPT) when k <= 16, LKH otherwise (not a proven optimum).
Paired Wilcoxon by seed, Holm-corrected over all tests: greedy vs ILP tour length (LKH) per
mesh, and nn vs 2opt, 2opt vs lkh per mesh and cover; a pair whose lengths are all identical
gets no test (n/a). One JSON per (mesh, seed) in <out>/setcover/<config hash>/, so a rerun with
the same config skips finished jobs. Code changes upstream (geometry/, setcover/, routing/) are
not seen by the hash: delete <out>/setcover/ after them.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import yaml
from scipy.stats import wilcoxon

from experiments.runner import coverage, default_stages, prepare_instance
from routing import distance_matrix
from setcover import set_cover
from tsp.routing_study import check_D
from tsp.study import environment, holm, lkh_seed, run, summarize, write_csv

COVERS = ["lazy", "ilp"]
METHODS = ["nn", "2opt", "christofides", "doubletree", "lkh"]
HK_MAX = 16


def job(args):
    mesh_cfg, seed, cfg, out = args
    path = out / f"{mesh_cfg['name']}_s{seed:02d}.json"
    if path.exists():
        return json.loads(path.read_text())
    inst = prepare_instance(mesh_cfg, seed, {**cfg, "cache_dir": None}, default_stages())
    rows = []
    for cover in COVERS:
        base = dict(mesh=mesh_cfg["name"], seed=seed, cover=cover)
        try:
            sel = set_cover(inst.vis, inst.areas, cfg["tau"], cover)
        except RuntimeError as e:  # ILP without a certified optimum: no tour, but keep a row
            rows.append({**base, "method": "", "status": str(e)})
            continue
        c: dict = {}
        t0 = time.perf_counter()
        D = distance_matrix(inst.cands[sel, :3], inst.voxels, counters=c, **cfg.get("distance", {}))
        d_time = time.perf_counter() - t0
        viol = check_D(D)
        np.save(out / f"D_{mesh_cfg['name']}_s{seed:02d}_{cover}.npy", D)
        np.save(out / f"idx_{mesh_cfg['name']}_s{seed:02d}_{cover}.npy", np.array(sel))
        k = len(sel)
        methods = METHODS + (["heldkarp"] if k <= HK_MAX else [])
        res = {m: run(D, m, **lkh_seed(m, seed)) for m in methods}
        ref = res["heldkarp" if k <= HK_MAX else "lkh"][0]
        for m, (L, t, _) in res.items():
            rows.append({**base, "method": m, "status": "ok", "k": k,
                         "coverage": coverage(inst.vis, inst.areas, sel), "length": L,
                         "gap": (L / ref - 1) * 100, "ref": "heldkarp" if k <= HK_MAX else "lkh",
                         "time": t, "d_time": d_time, "tri_violation": viol,
                         "n_snapped": c.get("n_snapped", 0)})
    path.write_text(json.dumps(rows))
    return rows


def paired(rows, a, b, key):
    """Wilcoxon p of a vs b paired by (mesh, seed); a and b select rows."""
    x = {(r["mesh"], r["seed"]): r["length"] for r in rows if a(r)}
    y = {(r["mesh"], r["seed"]): r["length"] for r in rows if b(r)}
    common = sorted(set(x) & set(y))
    d = np.array([x[s] - y[s] for s in common])
    p = None if not np.any(np.abs(d) > 1e-9) else wilcoxon(d).pvalue  # None: identical, no test
    return dict(test=key, n=len(common), median_diff=float(np.median(d)) if len(d) else "", p=p)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", type=Path, default=Path("configs/pipeline.yaml"))
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--workers", type=int, default=15)
    ap.add_argument("--out", type=Path, default=Path("results/tv3"))
    a = ap.parse_args()
    cfg = yaml.safe_load(a.config.read_text())
    key = hashlib.sha1(json.dumps(cfg, sort_keys=True).encode()).hexdigest()[:10]
    out = a.out / "setcover" / key  # cached rows are reused only for the same config
    out.mkdir(parents=True, exist_ok=True)
    print(environment(), flush=True)
    print(f"config {a.config} (hash {key}, cache {out}): tau {cfg['tau']}, candidates {cfg['candidates']}, camera {cfg['camera']}, "
          f"voxels {cfg['voxels']}, distance {cfg.get('distance')}; seeds 0..{a.seeds - 1}; "
          f"covers {COVERS}; heldkarp when k <= {HK_MAX}, else gap to LKH; LKH SEED = seed + 1", flush=True)
    jobs = [(m, s, cfg, out) for m in cfg["meshes"] for s in range(a.seeds)]
    rows = []
    with ProcessPoolExecutor(a.workers) as ex:
        for r in ex.map(job, jobs):
            rows += r
            print(f"  {r[0]['mesh']} seed {r[0]['seed']}: "
                  + ", ".join(f"{x['cover']} k={x['k']} lkh={x['length']:.1f}"
                              for x in r if x.get("method") == "lkh"), flush=True)
    ok = [r for r in rows if r["status"] == "ok"]
    failed = [r for r in rows if r["status"] != "ok"]
    print(f"\n{len(failed)} set covers without a tour: {[(r['mesh'], r['seed'], r['cover']) for r in failed]}")
    write_csv(ok, a.out / "setcover.csv")
    summarize(ok, ["mesh", "cover", "method"], ["k", "coverage", "length", "gap", "time"],
              a.out / "setcover_summary.csv")
    hk = [r for r in ok if r["ref"] == "heldkarp"]
    print(f"\nHeld-Karp reference on {len({(r['mesh'], r['seed'], r['cover']) for r in hk})} instances (k <= {HK_MAX})")
    print(f"worst triangle violation {max(r['tri_violation'] for r in ok):.3g}, "
          f"snapped viewpoints {sum(r['n_snapped'] for r in ok if r['method'] == 'nn')}")
    for m in METHODS + ["heldkarp"]:
        g = [r["gap"] for r in ok if r["method"] == m]
        g_hk = [r["gap"] for r in hk if r["method"] == m]
        if g:
            print(f"  {m:12s} max gap {max(g):6.2f} %  | vs OPT: max {max(g_hk, default=float('nan')):6.2f} %, "
                  f"hits {sum(x < 1e-6 for x in g_hk)}/{len(g_hk)}")

    tests = []
    for mesh in sorted({r["mesh"] for r in ok}):
        on = lambda **f: (lambda r: r["mesh"] == mesh and all(r[k] == v for k, v in f.items()))
        tests.append(paired(ok, on(cover="lazy", method="lkh"), on(cover="ilp", method="lkh"),
                            f"{mesh}: lazy vs ilp (lkh tour)"))
        for cover in COVERS:
            tests.append(paired(ok, on(cover=cover, method="nn"), on(cover=cover, method="2opt"),
                                f"{mesh} {cover}: nn vs 2opt"))
            tests.append(paired(ok, on(cover=cover, method="2opt"), on(cover=cover, method="lkh"),
                                f"{mesh} {cover}: 2opt vs lkh"))
    real = [t for t in tests if t["p"] is not None]
    for t, p in zip(real, holm([t["p"] for t in real])):
        t["p_holm"] = p
    for t in tests:
        if t["p"] is None:
            t["p"] = t["p_holm"] = "n/a (identical)"
    write_csv(tests, a.out / "setcover_tests.csv")
    print("\n== paired Wilcoxon by seed, Holm over all tests (median diff = first - second) ==")
    for t in tests:
        fmt = lambda v: v if isinstance(v, str) else f"{v:.2e}"
        print(f"  {t['test']:40s} n={t['n']:<3d} median diff {t['median_diff']:9.3f}  "
              f"p={fmt(t['p'])}  p_holm={fmt(t['p_holm'])}")


if __name__ == "__main__":
    main()
