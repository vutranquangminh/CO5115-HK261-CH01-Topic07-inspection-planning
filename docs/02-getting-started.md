# Getting Started

**Document version:** 1.0

**Last updated:** 2026-11-27

**Audience:** Every team member, and whoever reruns the project before submission

## 1. Tools

- Python 3.10 or newer. CI runs on 3.12.
- Git, and a GitHub account that has been added to the repository. Commit with that account.
- Nothing else. Solvers that need a separate install (for example LKH-3) are documented by the module that uses them.

## 2. First Run

```bash
git clone https://github.com/vutranquangminh/CO5115-HK261-CH01-Topic07-inspection-planning.git
cd CO5115-HK261-CH01-Topic07-inspection-planning
python -m venv .venv
.venv/bin/pip install -r requirements.txt     # Windows: .venv\Scripts\pip
.venv/bin/python -m pytest -q
```

A run with every test passing means the machine is ready.

## 3. Where Your Code Goes

| You are | Your folders | Your tests | Your report section |
|---|---|---|---|
| TV1 | `geometry/` | `tests/test_geometry*.py` | Problem model, visibility |
| TV2 | `setcover/` | `tests/test_setcover*.py` | Set cover |
| TV3 | `tsp/`, `bircher/` | `tests/test_tsp*.py`, `tests/test_bircher*.py` | TSP, Bircher |
| TV4 | `routing/`, `experiments/` | `tests/test_routing*.py`, `tests/test_experiments*.py` | Distances, experiments |
| TV5 | `extensions/`, `viz/` | `tests/test_extensions*.py` | Two-phase theory, extension |

Each module is a Python package with a `README.md` and exposes the functions frozen in `PLAN.md` section 3. What
flows between the modules is in [`03-pipeline-and-data.md`](03-pipeline-and-data.md).

## 4. Everyday Commands

```bash
python -m pytest -q                         # every unit test
python -m pytest tests/test_<module>.py -q  # one module
make run                                    # TV5: tests, full study (tables, figures), animations
make quick                                  # TV5: smoke test of the study, seconds
make serve                                  # TV5: local web viewer, http://localhost:8000/viz/
git switch main && git pull                 # before starting a branch
```

Commands that run experiments are documented by the module that owns them, and get a row here once they are merged.

## 5. Generated Files

| Path | Content | Committed |
|---|---|---|
| `data/cache/` | Shared `Vis_<mesh>_<seed>.npz` and `D_<mesh>_<seed>.npy` | No |
| `results/` | Tables and plots written by experiments | No |
| `.venv/` | The virtual environment | No |

Everything in `results/` has to be reproducible from a config and a command. Figures that go into the report are
copied into `report/` by the script that makes them.

## 6. Troubleshooting

- **`ModuleNotFoundError` for a project module:** run commands from the repository root, with `python -m ...`.
- **A package fails to install:** check the Python version first, then ask before pinning or replacing the package,
  because `requirements.txt` has to install on every member's machine.
- **A test passes locally and fails in CI:** look for an unseeded random number, a file that is not committed, or a
  path that only exists on your machine.
