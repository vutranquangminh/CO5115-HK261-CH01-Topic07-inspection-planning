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

`leg_polylines(points, voxels, D, tour)` rebuilds the flown path of a closed tour: one polyline per leg, of length
`D[a, b]`, including the chains that the metric closure introduced.

How a distance is computed: a pair in direct line of sight gets the Euclidean distance. Any other pair gets a grid
path shortened by string pulling. Those lengths are heuristic and can break the triangle inequality, so the matrix
always goes through the metric closure. Each closed entry represents a chain of legs in the voxel model.
With `smooth=False` the distances are exact shortest paths on the grid, which already form a metric; the closure then
changes nothing, and a unit test checks that.

Optional keywords of `distance_matrix`:

- `method="astar"` (default, one search per pair) or `"dijkstra"` (one search per source);
- `smooth=True` (default) or `False`;
- `allow_unreachable=False`: by default points with no collision-free route raise `UnreachableError`;
- `counters=<dict>`: filled with `nodes_expanded`, `heap_pops`, `heap_pushes`, `los_checks`, `los_pairs`,
  `searched_pairs`, `closure_updates`, `closure_max_reduction`, `n_snapped`, `n_unreachable_pairs`.

A point closer to the surface than the UAV radius is moved to the nearest free cell and counted in `n_snapped`.

The experiment runner filters viewpoints with `voxels.is_free(cands)` before visibility.
It rejects a distance result if any selected camera was snapped.

The floor defaults to the minimum mesh z plus the UAV radius, including outside
the original grid. Set `ground` to a world z value or `None` for a suspended object.
Closed components are filled. For open meshes four odd votes among six axial
rays also mark a cell as solid. Each ray counts contiguous runs of surface cells.
This heuristic can miss wide gaps or close narrow passages. It provides a grid
approximation, not a certificate of clearance on the continuous mesh.

For positive radii, the distance transform threshold adds half a voxel diagonal
to `inflate`. Conservative mode adds a full diagonal. A warning highlights radii
smaller than one cell. Inspect `n_surface`, `n_solid`, `n_inflated` (before the floor)
and `n_enclosed` (isolated air after inflation) separately in `grid.stats`.

Complexity, for k points and N free cells: O(k^2) sight checks; O(k N log N) for Dijkstra per source, up to
O(k^2 N log N) for A* per pair; O(k^3) for the closure.
