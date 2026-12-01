"""Shortest paths on the 26-connected voxel grid: Dijkstra, A*, line of sight.

All costs are in voxel units (1, sqrt(2), sqrt(3) per move); callers multiply by the
grid resolution. Nodes are flat indices of a :class:`routing.voxels.FlatGrid`.
"""
from __future__ import annotations

import math
from heapq import heappop, heappush

from .voxels import SQRT2, SQRT3, FlatGrid

INF = math.inf
_H2 = SQRT2 - 1.0
_H3 = SQRT3 - SQRT2
_TIE = 1e-12


def _count(counters: dict | None, **values: int) -> None:
    if counters is not None:
        for key, value in values.items():
            counters[key] = counters.get(key, 0) + value


def dijkstra(grid: FlatGrid, source: int, targets=None, counters: dict | None = None):
    """Single-source shortest paths, stopping once every target is settled.

    Returns ``(dist, parent)`` dicts over the settled and frontier nodes; only settled
    nodes (all targets, when reachable) carry final distances.

    Each node is settled once and each of its 26 moves relaxed once, so the cost is
    O(N log N) time and O(N) memory for N free cells (binary heap, lazy deletion).
    """
    blocked, nbrs = grid.blocked, grid.nbrs
    remaining = set(targets) if targets is not None else None
    dist = {source: 0.0}
    parent = {source: source}
    closed = set()
    heap = [(0.0, source)]
    pops = pushes = expanded = 0
    while heap:
        d, u = heappop(heap)
        pops += 1
        if u in closed:
            continue
        closed.add(u)
        expanded += 1
        if remaining is not None:
            remaining.discard(u)
            if not remaining:
                break
        for off, cost in nbrs:
            v = u + off
            if blocked[v] or v in closed:
                continue
            nd = d + cost
            if nd < dist.get(v, INF):
                dist[v] = nd
                parent[v] = u
                heappush(heap, (nd, v))
                pushes += 1
    _count(counters, nodes_expanded=expanded, heap_pops=pops, heap_pushes=pushes)
    settled = {v: dist[v] for v in closed}
    return settled, parent


def astar(grid: FlatGrid, source: int, target: int, counters: dict | None = None):
    """Shortest path between two cells. Returns ``(cost, path)`` or ``(inf, None)``.

    The heuristic is the exact distance on an obstacle-free 26-connected grid,
    ``h = dx + (sqrt2 - 1) dy + (sqrt3 - sqrt2) dz`` with ``dx >= dy >= dz`` the sorted
    axis offsets. It never overestimates and is consistent (one move changes h by at
    most its cost), so the first time the target is popped its cost is optimal and no
    node is expanded twice. Worst case O(N log N), same as Dijkstra.
    """
    if source == target:
        return 0.0, [source]
    blocked, nbrs, nyz, nz = grid.blocked, grid.nbrs, grid.nyz, grid.nz
    tx, r = divmod(target, nyz)
    ty, tz = divmod(r, nz)

    def h(v: int) -> float:
        x, r = divmod(v, nyz)
        y, z = divmod(r, nz)
        dx, dy, dz = abs(x - tx), abs(y - ty), abs(z - tz)
        if dx < dy:
            dx, dy = dy, dx
        if dy < dz:
            dy, dz = dz, dy
        if dx < dy:
            dx, dy = dy, dx
        return dx + _H2 * dy + _H3 * dz

    g = {source: 0.0}
    parent = {source: source}
    closed = set()
    h0 = h(source)
    heap = [(h0, h0, source)]  # (f, h, node): ties on f go to the node nearer the target
    pops = pushes = expanded = 0
    found = False
    while heap:
        _, _, u = heappop(heap)
        pops += 1
        if u in closed:
            continue
        if u == target:
            found = True
            break
        closed.add(u)
        expanded += 1
        gu = g[u]
        for off, cost in nbrs:
            v = u + off
            if blocked[v] or v in closed:
                continue
            ng = gu + cost
            if ng < g.get(v, INF):
                g[v] = ng
                parent[v] = u
                hv = h(v)
                heappush(heap, (ng + hv, hv, v))
                pushes += 1
    _count(counters, nodes_expanded=expanded, heap_pops=pops, heap_pushes=pushes)
    if not found:
        return INF, None
    return g[target], reconstruct(parent, source, target)


def reconstruct(parent: dict, source: int, target: int) -> list[int]:
    """Path from source to target following parent pointers."""
    path = [target]
    while path[-1] != source:
        path.append(parent[path[-1]])
    path.reverse()
    return path


def line_of_sight(grid: FlatGrid, a, b, counters: dict | None = None) -> bool:
    """True when the segment a-b crosses no blocked cell.

    ``a`` and ``b`` are float coordinates in the padded grid frame (cell = floor).
    Exact voxel traversal (Amanatides & Woo): O(number of cells crossed). A segment that
    only touches an edge or corner shared with a blocked cell counts as free, which
    matches the diagonal moves of the 26-connected graph.
    """
    _count(counters, los_checks=1)
    blocked, ny, nz = grid.blocked, grid.ny, grid.nz
    ax, ay, az = a
    bx, by, bz = b
    ix, iy, iz = int(math.floor(ax)), int(math.floor(ay)), int(math.floor(az))
    ex, ey, ez = int(math.floor(bx)), int(math.floor(by)), int(math.floor(bz))
    dx, dy, dz = bx - ax, by - ay, bz - az

    def setup(i: int, p: float, d: float):
        if d > 0:
            return 1, (i + 1 - p) / d, 1.0 / d
        if d < 0:
            return -1, (i - p) / d, -1.0 / d
        return 0, INF, INF

    sx, tmx, tdx = setup(ix, ax, dx)
    sy, tmy, tdy = setup(iy, ay, dy)
    sz, tmz, tdz = setup(iz, az, dz)
    while True:
        if blocked[(ix * ny + iy) * nz + iz]:
            return False
        if ix == ex and iy == ey and iz == ez:
            return True
        m = min(tmx, tmy, tmz)
        if m > 1.0:
            return True
        if tmx - m < _TIE:
            ix += sx
            tmx += tdx
        if tmy - m < _TIE:
            iy += sy
            tmy += tdy
        if tmz - m < _TIE:
            iz += sz
            tmz += tdz


def string_pull(grid: FlatGrid, pts: list, counters: dict | None = None) -> list:
    """Shorten a polyline by skipping vertices while the shortcut stays in sight.

    Greedy forward scan: from the current vertex, advance as long as the next vertex is
    visible. Consecutive input vertices are taken to be mutually reachable. O(m) sight
    checks for m vertices. The result is collision-free but not necessarily shortest.
    """
    out = [pts[0]]
    i, n = 0, len(pts)
    while i < n - 1:
        j = i + 1
        while j + 1 < n and line_of_sight(grid, pts[i], pts[j + 1], counters):
            j += 1
        out.append(pts[j])
        i = j
    return out
