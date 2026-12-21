# tsp

Phase 2: a closed tour over the metric-closed distance matrix `D` from `routing/`.

```python
from tsp import solve_tour, tour_length

tour = solve_tour(D, "2opt", start=0, counters=c)   # list[int], starts at `start`, not closed
L = tour_length(D, tour)
```

| Method | File | Guarantee | Cost |
|---|---|---|---|
| `nn` | `nn.py` | none (worst case Θ(log n) · OPT) | O(n²) |
| `2opt` | `two_opt.py` | local optimum; with `neighbour_k=10` (default) only of the restricted neighbourhood, `neighbour_k=None` scans all pairs | O(n·k) per pass with lists, O(n²) without |
| `heldkarp` | `held_karp.py` | exact, n ≤ 16 | O(n² 2ⁿ) time, O(n 2ⁿ) memory |
| `doubletree` | `double_tree.py` | ≤ 2 · OPT on a metric | O(n²) |
| `christofides` | `christofides.py` | ≤ 1.5 · OPT on a metric (MST, then networkx min-weight matching, Euler circuit) | O(n³) |
| `lkh` | `lkh.py` | none, the external LKH-3 reference | external |
| `identity` | | order 0..k-1, the runner's baseline | O(n) |

Unknown methods and options raise. Options: `2opt` takes `neighbour_k`, `init`, `max_rounds`;
`lkh` takes `seed`, `runs`, `max_trials`, `time_limit`, `scale`, `lkh_bin`. Counters are written
into `counters` (`two_opt_evals`, `two_opt_moves`, `two_opt_rounds`, `heldkarp_transitions`, ...).

## LKH-3

LKH-3 is K. Helsgaun's solver, used as a reference only; `lkh.py` is a wrapper that writes a
TSPLIB `FULL_MATRIX` file (D × `scale`, rounded) and reads the tour back. Without the binary the
LKH tests are skipped, `tsp.study` drops the LKH rows with a warning, and `solve_tour(D, "lkh")`
raises.

Linux / macOS (needs gcc or clang and make):

```bash
# download LKH-3.0.x.tgz from http://webhotel4.ruc.dk/~keld/research/LKH-3/ (or clone the mirror below)
tar xzf LKH-3.0.*.tgz && cd LKH-3.0.*/ && make
export LKH_BIN="$PWD/LKH"
```

Windows: the author's page also offers a stand-alone `LKH-3.exe`. When the page cannot be
reached, build it from the mirror the study used, https://github.com/c4v4/LKH3 at commit
`5bd63680970445d4a595ca2c966ac593b0b32ad1` (LKH-3.0.6), with three build-only changes:

1. `SRC/Makefile`: comment out `CUSTOM=-DCAVA_CUSTOM`, so the original LKH-3 code is compiled;
2. `SRC/Penalty_CVRPTW.c` line 337: `petalP +=` → `P +=` (a typo in the non-custom branch; CVRPTW
   code, never reached for TSP);
3. `SRC/GetTime.c`: leave `HAVE_GETRUSAGE` undefined (no `getrusage` on Windows).

```bash
pip install ziglang
cd LKH3/SRC
python -m ziglang cc -target x86_64-windows-gnu -O3 -DTWO_LEVEL_TREE -fcommon -w -IINCLUDE *.c -o LKH-3.exe -lm
setx LKH_BIN "C:\path\to\LKH-3.exe"
```

Check: `pytest tests/test_tsp.py tests/test_tsplib.py` runs 0 skipped, and eil51 gives 426.

## Studies

- `python -m tsp.study`: random points and TSPLIB, 30 seeds: gaps to Held-Karp / the TSPLIB
  optimum, Wilcoxon + Holm, OPT hits, scaling n = 50..1000. Output in `results/tv3/`.
- `python -m tsp.routing_study`: the same solvers on `routing.distance_matrix` of TV4's
  synthetic L block, against the Euclidean matrix of the same viewpoints.
- `python -m bircher.bigben`: the phase-2 gap on the two-phase `D` of BigBen (see `bircher/`).

The seed draws the instance (random points, viewpoints) or the start vertex (TSPLIB); LKH gets
`SEED = seed + 1`. Fixture results show that the solvers work; only the BigBen run uses the
real modules and a benchmark mesh.
