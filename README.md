# Inspection Planning (CO5115, Topic 7)

Group project for **Advanced Algorithms (CO5115)**, graduate program, semester HK261, class CH01 (MSc Computer
Science, HCMUT). Topic 7: **3D coverage / inspection: viewpoint + set cover + TSP**.

A UAV with a camera has to photograph the whole surface of a 3D structure. The team solves it in two phases, both
NP-hard: choose few viewpoints that see the surface (set cover), then join them into a short collision-free tour (TSP).

- **Internal submission deadline: 23/12/2026.** The only hard deadline is the LMS submission, at least 2 days before
  the final exam; the internal date moves earlier if the exam does.
- Assignment, deliverables and grading: [REQUIREMENTS.md](./REQUIREMENTS.md)
- Roles, frozen interfaces, timeline and team rules: [PLAN.md](./PLAN.md)
- How to work in this repository: [AGENTS.md](./AGENTS.md)
- Every other document: [docs/00-index.md](./docs/00-index.md)

## Modules

| Folder | Owner | What it does |
|---|---|---|
| `geometry/` | TV1 | Load and simplify the mesh, camera model, candidate viewpoints, ray casting to the visibility matrix |
| `setcover/` | TV2 | Greedy, lazy greedy, ILP partial cover, LP relaxation |
| `tsp/`, `bircher/` | TV3 | NN, 2-opt, Held-Karp, double-tree, Christofides, LKH-3 wrapper; Bircher 2016 resampling loop |
| `routing/`, `experiments/` | TV4 | Collision-free distance matrix; experiment runner, statistics, plots |
| `extensions/`, `viz/` | TV5 | Distance-aware greedy, joint GA or ACO; coverage and tour animation |
| `report/` | everyone | Report sources; each owner writes the section of their module |

## Setup

```bash
python -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python -m pytest -q
```

Python 3.10 or newer. More in [docs/02-getting-started.md](./docs/02-getting-started.md).
