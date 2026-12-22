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
- Report draft, one tab per member: [Google Doc](https://docs.google.com/document/d/1xNC5m16k3KUtprLg7my9t1O7X8L_QAO_AR5QtOYWm50/edit)

## Team

| Role | Member | GitHub | Modules | Report and video |
|---|---|---|---|---|
| TV1, team lead | Nguyễn Hoàng Việt | `NHViet03` | `geometry/` | Problem model, visibility, ray casting; assembles the report |
| TV2 | Phạm Thành Đạt | `datpham-devops` | `setcover/` | Set cover: hardness, H(n) proof, gap against ILP / LP |
| TV3 | Thiều Huy Hoàng | `hoangthieu-bk` | `tsp/`, `bircher/` | TSP: bounds 2 and 1.5, 2-opt, gap, Bircher 2016 |
| TV4 | Vũ Trần Quang Minh | `vutranquangminh` | `routing/`, `experiments/` | Collision-free distances, scaling, statistical tests |
| TV5 | Tiến Trần (Alan) | `TrNgTien` | `extensions/`, `viz/` | Two-phase theory, joint methods, animation |

Pull requests are reviewed in a ring: TV2 reviews TV1, TV3 reviews TV2, TV4 reviews TV3, TV5 reviews TV4, TV1 reviews
TV5.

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

## Run the four benchmark pipelines

Use Python 3.12 for the same environment as CI. Install the dependencies above and
build Keld Helsgaun's LKH-3 separately. The commands below reproduce the macOS build
from the [mirror credited by TV3](https://github.com/c4v4/LKH3/tree/5bd63680970445d4a595ca2c966ac593b0b32ad1).
They disable the fork's custom algorithm changes and fix a compilation typo in the
unused CVRPTW code. The checkout and executable stay under the ignored `.local/` directory.

```bash
git clone https://github.com/c4v4/LKH3.git .local/LKH3
git -C .local/LKH3 checkout 5bd63680970445d4a595ca2c966ac593b0b32ad1
sed -i.bak '337s/petalP +=/P +=/' .local/LKH3/SRC/Penalty_CVRPTW.c
make -C .local/LKH3 CUSTOM=
export LKH_BIN="$PWD/.local/LKH3/LKH"
make test
make pipeline
```

The [benchmark config](configs/pipeline.yaml) runs four meshes and 30 seeds with
greedy or ILP followed by NN + 2-opt or LKH. Check `results/pipeline/runs.csv`
for failures and both coverage denominators before interpreting the summaries.
See [experiment details](experiments/README.md) and [routing notes](report/04-routing-notes.md).
