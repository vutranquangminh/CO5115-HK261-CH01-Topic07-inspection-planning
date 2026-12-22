"""Stand-in: the 'triangles' are points on the unit sphere; a viewpoint sees triangle f when it
lies in a cone around the normal of f, 0.3-0.6 from the surface. Enough to check the loop before
the real geometry/ and routing/ exist. Results on this stand-in are never reported."""
import numpy as np
import pytest

from bircher import bircher_plan
from tsp import solve_tour, tour_length


def make_fixture(n_faces=40, seed=0):
    rng = np.random.default_rng(seed)
    N = rng.normal(size=(n_faces, 3))
    N /= np.linalg.norm(N, axis=1, keepdims=True)

    def sample_fn(f, n, rng):
        out = np.zeros((n, 5))
        for r in range(n):
            while True:
                d = N[f] + 0.5 * rng.normal(size=3)
                d /= np.linalg.norm(d)
                if d @ N[f] > np.cos(np.radians(40)):
                    break
            out[r, :3] = N[f] * 1.0 + d * rng.uniform(0.3, 0.6)
        return out

    def cost_fn(vps):
        P = vps[:, :3]
        return np.linalg.norm(P[:, None] - P[None], axis=-1)

    return list(range(n_faces)), sample_fn, cost_fn


def test_bircher_tour_gets_shorter():
    faces, sample_fn, cost_fn = make_fixture()
    c = {}
    vps, tour, hist = bircher_plan(faces, sample_fn, cost_fn, n_iter=15,
                                   tsp_method="2opt", counters=c)
    assert sorted(tour) == list(range(len(faces)))
    assert min(hist) < hist[0]                     # resampling shortened the tour
    assert tour_length(cost_fn(vps), tour) == min(hist)


def test_stop_rule_ignores_a_longer_round_and_returns_the_best():
    """Scripted lengths 10, 12, 11.999: a longer round does not stop the loop, a gain under tol does."""
    faces, sample_fn, base_cost = make_fixture(n_faces=8)
    lengths = iter([10.0, 12.0, 11.999, 5.0])
    first = {}

    def cost_fn(vps):
        D = base_cost(vps)
        first.setdefault("vps", vps.copy())
        L = tour_length(D, solve_tour(D, "nn"))
        return D * (next(lengths) / L)  # nn on a scaled D gives the same tour, scaled length

    vps, tour, hist = bircher_plan(faces, sample_fn, cost_fn, n_iter=10, tol=1e-3, tsp_method="nn")
    assert hist == pytest.approx([10.0, 12.0, 11.999])  # stopped at the third round
    assert np.array_equal(vps, first["vps"])           # best round = the first one
