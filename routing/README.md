# routing

Collision-free flight distances between viewpoints.

```python
from routing import build_voxels, distance_matrix

voxels = build_voxels(mesh, res=0.5, inflate=0.4)   # mesh needs .vertices and .faces
D = distance_matrix(points, voxels)                 # (k, k), symmetric, metric-closed
```

| File | Content |
|---|---|
| `voxels.py` | Surface sampling at `res / 2`, interior fill, inflation by the UAV radius with a Euclidean distance transform |
| `search.py` | Dijkstra and A* on the 26-connected grid (binary heap), exact voxel line of sight, string pulling |
| `metric.py` | Floyd-Warshall metric closure, triangle inequality check |
| `distance.py` | The distance matrix, and the cache file `data/cache/D_<mesh>_<seed>.npy` |

How a distance is computed: a pair in direct line of sight gets the Euclidean distance. Any other pair gets a grid
path shortened by string pulling. Those lengths are heuristic and can break the triangle inequality, so the matrix
always goes through the metric closure. Every closed entry is still a chain of real legs, so it stays flyable.
With `smooth=False` the distances are exact shortest paths on the grid, which already form a metric; the closure then
changes nothing, and a unit test checks that.

Optional keywords of `distance_matrix`:

- `method="astar"` (default, one search per pair) or `"dijkstra"` (one search per source);
- `smooth=True` (default) or `False`;
- `allow_unreachable=False`: by default points with no collision-free route raise `UnreachableError`;
- `counters=<dict>`: filled with `nodes_expanded`, `heap_pops`, `heap_pushes`, `los_checks`, `los_pairs`,
  `searched_pairs`, `closure_updates`, `closure_max_reduction`, `n_snapped`, `n_unreachable_pairs`.

A point closer to the surface than the UAV radius is moved to the nearest free cell and counted in `n_snapped`.

Clearance is measured between cell centres, so it can be short by up to `sqrt(3) * res`.
`build_voxels(..., conservative=True)` adds that slack to the inflation.

Complexity, for k points and N free cells: O(k^2) sight checks; O(k N log N) for Dijkstra per source, up to
O(k^2 N log N) for A* per pair; O(k^3) for the closure.
